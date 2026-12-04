module mod_coupled_projection

implicit none
private

public assemble_system, project_only

contains

  !> Constructor for project_particles
  !> Be sure to use keyword arguments when initializing, to avoid confusion
  subroutine assemble_system(node_list, element_list, mpi_comm_world, a_mat, filter, filter_hyper, filter_parallel, apply_dirichlet, system_size, n_dof)
    use data_structure, only: type_element_list, type_node_list
    use mod_sparse_matrix, only: type_SP_MATRIX
  
    ! Declare the input variables
    type(type_node_list),    intent(in)    :: node_list
    type(type_element_list), intent(in)    :: element_list

    integer,                 intent(in)    :: mpi_comm_world

    real*8,                  intent(in)    :: filter, filter_hyper, filter_parallel

    logical,                 intent(in)    :: apply_dirichlet

    ! Declare the output variables
    integer,                 intent(out)   :: system_size
    integer,                 intent(out)   :: n_dof

    type(type_SP_MATRIX),    intent(inout) :: a_mat

    ! Assemble the projection matrix
    call assemble_projection_matrix(node_list, element_list,                       &
                                    mpi_comm_world, a_mat,                         &
                                    filter, filter_hyper, filter_parallel,         &
                                    apply_dirichlet_condition_in=apply_dirichlet)

    ! Set system size and degrees of freedom
    system_size = a_mat%ng
    n_dof = system_size

  end subroutine assemble_system


  !> Gather all of the rhs-es into a single matrix and feed it to mumps, and then
  !> broadcast the result
  subroutine project_only(this, sim)
    use mod_projection_type, only: t_projection

    use mod_solve_sparse_projection, only: solve_sparse_projection_system
    use mod_particle_sim, only: particle_sim
    use mod_parameters, only: n_tor, n_vertex_max, n_degrees
    use phys_module, only: n_aux_var, treat_axis
    use data_structure, only: init_node
    use mod_axis_treatment, only: transform_projection_rhs_for_axis_element, new_to_old_dofs_on_the_axis

    use mpi_mod
    use mod_event

    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: ieee_exceptions

    !$ use omp_lib
    class(t_projection), intent(inout) :: this
    type(particle_sim), intent(inout)    :: sim
    integer :: my_id, ierr
    integer :: in, i_elm, i, j, k, i_var, i_start, i_tor
    integer :: index_large_i, inode, index
    real*8  :: t0, t1, ostart, oend, mmm(3), mmm2(3)
    real*8  :: rhs_elm(n_degrees,n_vertex_max,n_tor), y_node(n_degrees), old_dofs(4)
    integer, allocatable :: recv_counts(:), recv_disp(:)
    integer :: n_rhs, n_rhs_f, i_rhs
    integer :: in_local, in_global, index_n, id_master_in_world
    logical :: halt(size(IEEE_USUAL,1)), found_nan

    call MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)
    call cpu_time(t0)
    !$ ostart = omp_get_wtime()

    ! Safety checks
    if (.not. allocated(sim%groups)) return
    
    if (.not. allocated(this%rhs)) then
      n_rhs = 0
    else
      n_rhs = size(this%rhs,5)
    end if

    if (.not. allocated(this%rhs_f)) then
      n_rhs_f = 0
    else 
      n_rhs_f = size(this%rhs_f,5)
    end if

    ! reinitialise the storage node_list to ensure all projections fit
    do i=1, this%node_list%n_nodes
      call init_node(this%node_list%node(i), n_rhs_f+n_rhs)
    enddo

    this%rhs_vec%nrhs = (n_rhs + n_rhs_f)
    this%rhs_vec%n = this%system_size

    if (this%n_dof .ne. this%rhs_vec%n) then
      write(*,*) 'FATAL : n_tor*this%n_dof .ne. this%rhs_vec%n'
      write(*,*) this%n_dof,  this%rhs_vec%n
    endif

    if (associated(this%rhs_vec%val)) then
      deallocate(this%rhs_vec%val); this%rhs_vec%val => Null()
    endif
    allocate(this%rhs_vec%val(this%rhs_vec%n * this%rhs_vec%nrhs * n_tor))
    this%rhs_vec%val = 0.d0

    if (treat_axis) then
    do i_rhs=1,n_rhs
      i_start =  this%rhs_vec%n * (i_rhs-1)
      do i_elm=1,this%element_list%n_elements
        rhs_elm = this%rhs(:, :, i_elm, :, i_rhs)
        if (treat_axis) call transform_projection_rhs_for_axis_element(this%node_list, this%element_list%element(i_elm), i_elm, rhs_elm, n_tor)
        do i=1,n_vertex_max
          inode = this%element_list%element(i_elm)%vertex(i)
          do j=1,n_degrees
            do in=1, n_tor
              index_large_i = n_tor * (this%node_list%node(inode)%index(j)-1) + in + i_start ! base index in the main matrix + rhs index
              this%rhs_vec%val(index_large_i) = this%rhs_vec%val(index_large_i) + rhs_elm(j, i, in)
            enddo
          enddo
        enddo
      enddo
    enddo

    else
    do i_rhs=1,n_rhs
      i_start =  this%rhs_vec%n * (i_rhs-1)
      do i_elm=1,this%element_list%n_elements
        do i=1,n_vertex_max
          inode = this%element_list%element(i_elm)%vertex(i)
          do j=1,n_degrees
            do in=1, n_tor
              index_large_i = n_tor * (this%node_list%node(inode)%index(j)-1) + in + i_start ! base index in the main matrix + rhs index
              this%rhs_vec%val(index_large_i) = this%rhs_vec%val(index_large_i) + this%rhs(j, i, i_elm, in, i_rhs)
            enddo
          enddo
        enddo
      enddo
    enddo

    endif

    if (treat_axis) then
    do i_rhs=1,n_rhs_f
      ! Fill projection function part
      i_start =  this%rhs_vec%n * (n_rhs + i_rhs - 1)
      do i_elm=1,this%element_list%n_elements 
        rhs_elm = this%rhs_f(:, :, i_elm, :, i_rhs)
        if (treat_axis) call transform_projection_rhs_for_axis_element(this%node_list, this%element_list%element(i_elm), i_elm, rhs_elm, n_tor)
        do i=1,n_vertex_max
          inode = this%element_list%element(i_elm)%vertex(i)
          do j=1,n_degrees
            do in=1, n_tor
            index_large_i = n_tor * (this%node_list%node(inode)%index(j)-1) + in + i_start ! base index in the main matrix + rhs index
            this%rhs_vec%val(index_large_i) = this%rhs_vec%val(index_large_i) + rhs_elm(j, i, in)
            enddo
          enddo
        enddo
      enddo
    enddo

    else
    do i_rhs=1,n_rhs_f
      ! Fill projection function part
      i_start =  this%rhs_vec%n * (n_rhs + i_rhs - 1)
      do i_elm=1,this%element_list%n_elements
        do i=1,n_vertex_max
          inode = this%element_list%element(i_elm)%vertex(i)
          do j=1,n_degrees
            do in=1, n_tor
            index_large_i = n_tor * (this%node_list%node(inode)%index(j)-1) + in + i_start ! base index in the main matrix + rhs index
            this%rhs_vec%val(index_large_i) = this%rhs_vec%val(index_large_i) + this%rhs_f(j, i, i_elm, in, i_rhs)
            enddo
          enddo
        enddo
      enddo
    enddo

    endif

    if (this%my_id .eq. 0) then
      call MPI_Reduce(MPI_IN_PLACE,    this%rhs_vec%val,this%rhs_vec%n*this%rhs_vec%nrhs, MPI_REAL8, MPI_SUM, 0, this%mpi_comm_world, ierr)
    else
      call MPI_Reduce(this%rhs_vec%val,this%rhs_vec%val,this%rhs_vec%n*this%rhs_vec%nrhs, MPI_REAL8, MPI_SUM, 0, this%mpi_comm_world, ierr)
    endif

    if (allocated(this%rhs)) this%rhs = 0.d0
    if (allocated(this%rhs_f)) this%rhs_f = 0.d0

    call ieee_get_halting_mode(IEEE_USUAL, halt)
    call ieee_set_halting_mode(IEEE_USUAL, [.false., .false., .false.])

    call solve_sparse_projection_system(this%a_mat, this%rhs_vec, this%solver)

    call ieee_set_halting_mode(IEEE_USUAL, halt)

    call MPI_BARRIER(this%mpi_comm_world, ierr)

    ! Write the solution to the node_list
    if (this%my_id .eq. 0) then

      do i_var=1,n_rhs+n_rhs_f
    
        found_nan = .false.
        
        do i=1,this%node_list%n_nodes

          if (treat_axis) then
          do i_tor=1,n_tor

            do k=1,n_degrees
              index = this%node_list%node(i)%index(k)
              y_node(k) = this%rhs_vec%val(n_tor*(index - 1) + i_tor + this%rhs_vec%n * (i_var - 1))
            enddo

            ! The axis nodes share the new dofs, transform them back to the old ones of this node
            if (treat_axis .and. this%node_list%node(i)%axis_node) then
              call new_to_old_dofs_on_the_axis(this%node_list, i, y_node(1:4), old_dofs)
              y_node(1:4) = old_dofs
            endif

            do k=1,n_degrees
              this%node_list%node(i)%deltas(i_tor, k, i_var) = y_node(k) - this%node_list%node(i)%values(i_tor, k, i_var)
              this%node_list%node(i)%values(i_tor, k, i_var) = y_node(k)
            enddo    ! order

          end do
          
          else
          do k=1,n_degrees

            index = this%node_list%node(i)%index(k)

            do i_tor=1,n_tor
              this%node_list%node(i)%deltas(i_tor, k, i_var) = this%rhs_vec%val(n_tor*(index - 1) + i_tor + this%rhs_vec%n * (i_var - 1)) - this%node_list%node(i)%values(i_tor, k, i_var)
              this%node_list%node(i)%values(i_tor, k, i_var) = this%rhs_vec%val(n_tor*(index - 1) + i_tor + this%rhs_vec%n * (i_var - 1))
            end do

          enddo    ! order

          endif

          ! Check for NaNs in the projection
          if (any(ieee_is_nan(this%node_list%node(i)%values(:,:,i_var))) .or. any(ieee_is_nan(this%node_list%node(i)%deltas(:,:,i_var)))) then
            found_nan = .true.
          end if
        
        enddo      ! nodes

        if (found_nan) then
          write(*,*) "Found NaNs in projection number ", i_var
        end if

      enddo
    endif

    call MPI_BARRIER(this%mpi_comm_world, ierr)

    call broadcast_nodes(this%my_id, this%node_list)

#ifdef DEBUG
      call cpu_time(t1)
      !$ oend = omp_get_wtime()
      !$ mmm = mpi_minmeanmax(t1-t0)
      !$ mmm2 = mpi_minmeanmax(oend-ostart)
      if (this%my_id .eq. 0) then
        write(*,"(A,3g12.5)") "projection cpu time", mmm
        !$ write(*,"(A,3g12.5)") "projection wall time", mmm2
      end if
#endif

  end subroutine project_only

  subroutine assemble_projection_matrix(node_list, element_list, this_mpi_comm_world, a_mat, &
                                        filter, filter_hyper, filter_parallel, apply_dirichlet_condition_in)
    use data_structure, only: type_node_list, type_element_list
    use mod_sparse_matrix, only: type_SP_MATRIX
    use phys_module, only: treat_axis
    implicit none
    type(type_node_list), intent(in) :: node_list
    type(type_element_list), intent(in) :: element_list
    integer, intent(in) :: this_mpi_comm_world
    type(type_SP_MATRIX) :: a_mat
    real*8, intent(in) :: filter, filter_hyper, filter_parallel
    logical, intent(in), optional :: apply_dirichlet_condition_in

    if (treat_axis) then
      call assemble_projection_matrix_axis(node_list, element_list, this_mpi_comm_world, a_mat, &
        filter, filter_hyper, filter_parallel, apply_dirichlet_condition_in)
    else
      call assemble_projection_matrix_original(node_list, element_list, this_mpi_comm_world, a_mat, &
        filter, filter_hyper, filter_parallel, apply_dirichlet_condition_in)
    endif
  end subroutine assemble_projection_matrix

#define COUPLED_PROJECTION_ASSEMBLE assemble_projection_matrix_original
#include "coupled_projection_assembly.h"
#undef COUPLED_PROJECTION_ASSEMBLE

#define COUPLED_PROJECTION_AXIS_BASIS
#define COUPLED_PROJECTION_ASSEMBLE assemble_projection_matrix_axis
#include "coupled_projection_assembly.h"
#undef COUPLED_PROJECTION_ASSEMBLE
#undef COUPLED_PROJECTION_AXIS_BASIS



subroutine my_fft(in_fft,out_fft,n)

  implicit none

  real*8     :: in_fft(*)
  complex*16 :: out_fft(*)

  integer    :: i, n
  real*8     :: tmp_fft(2*n+2)

  tmp_fft(1:n) = in_fft(1:n)

  call RFT2(tmp_fft,n,1)

  do i=1,n
    out_fft(i) = cmplx(tmp_fft(2*i-1),tmp_fft(2*i))
  enddo

  return
end subroutine my_fft

end module mod_coupled_projection
