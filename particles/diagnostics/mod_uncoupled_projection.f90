module mod_uncoupled_projection

implicit none
private

public assemble_system, project_only
public assemble_projection_matrix, assemble_projection_matrix_n0 !< for testing purpouse

contains
  subroutine assemble_system(node_list, element_list, n_tor_local, i_tor_local,  &
                                  this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                                  a_mat, area, volume,                                         &
                                  filter, filter_hyper, filter_parallel,                       &
                                  filter_n0, filter_hyper_n0, filter_parallel_n0,              &
                                  integral_weights, do_zonal,                                  &
                                  apply_dirichlet_condition_in,                                &
                                  system_size, n_dof)

    use data_structure, only: type_node_list, type_element_list
    use mod_sparse_matrix, only: type_SP_MATRIX

    implicit none

    type (type_node_list), intent(in)    :: node_list 
    type (type_element_list), intent(in) :: element_list
    integer, intent(in)                  :: n_tor_local, i_tor_local
    integer, intent(in)                  :: this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master
    real*8, intent(in)                   :: filter,    filter_hyper,    filter_parallel    !< normal, hyper and parallel smoothing
    real*8, intent(in)                   :: filter_n0, filter_hyper_n0, filter_parallel_n0 !< for n=0
    logical, intent(in), optional        :: do_zonal
    logical, intent(in), optional        :: apply_dirichlet_condition_in
    real*8, intent(out), dimension(:), allocatable :: integral_weights !< these will be filled with the volume of each basis function
    real*8, intent(out)                  :: area, volume

    integer,                 intent(out)   :: system_size
    integer,                 intent(out)   :: n_dof

    type(type_SP_MATRIX),    intent(inout) :: a_mat

    if (n_tor_local .eq. 1) then

      call assemble_projection_matrix_n0(node_list, element_list, n_tor_local, i_tor_local,  & 
                                this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                                a_mat, area, volume,                                         &
                                filter_n0, filter_hyper_n0, filter_parallel_n0,              &
                                integral_weights=integral_weights, do_zonal=do_zonal,        &
                                apply_dirichlet_condition_in=apply_dirichlet_condition_in) 
      
      system_size = a_mat%ng
      n_dof = system_size / 2.d0
    
    else

      call assemble_projection_matrix(node_list, element_list, n_tor_local, i_tor_local,  &
                            this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,   &
                            a_mat, filter, filter_hyper, filter_parallel,                 &
                            apply_dirichlet_condition_in=apply_dirichlet_condition_in)
      
      system_size = a_mat%ng
      n_dof = system_size / n_tor_local
    
    endif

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
    real*8  :: rhs_elm(n_degrees,n_vertex_max,n_tor), y_node(n_degrees,n_tor+1), old_dofs(4)
    real*8,  allocatable :: my_rhs(:,:), y_tmp(:)
    integer, allocatable :: recv_counts(:), recv_disp(:)
    integer :: n_rhs, n_rhs_f, i_rhs, n_tor_local, i_tor_local, n_loc_n
    integer :: in_local, in_global, index_n, id_master_in_world, offset, i_glob1, i_glob2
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

    n_tor_local = this%n_tor_local
    i_tor_local = this%i_tor_local

    this%rhs_vec%nrhs = (n_rhs + n_rhs_f)
    this%rhs_vec%n = this%system_size

    if (2*this%n_dof .ne. this%rhs_vec%n) then
      write(*,*) 'FATAL : 2*this%n_dof .ne. this%rhs_vec%n'
      write(*,*) n_tor_local*this%n_dof,  this%rhs_vec%n
    endif

    if (associated(this%rhs_vec%val)) then
      deallocate(this%rhs_vec%val); this%rhs_vec%val => Null()
    endif
    allocate(this%rhs_vec%val(this%rhs_vec%n*this%rhs_vec%nrhs))
    this%rhs_vec%val = 0.d0

    allocate(my_rhs(this%rhs_vec%n * this%rhs_vec%nrhs, (n_tor+1)/2))
    
    my_rhs = 0.d0

    if (treat_axis) then
    do i_rhs=1,n_rhs

      i_start =  this%rhs_vec%n * (i_rhs-1)
          
      do i_elm=1,this%element_list%n_elements

        rhs_elm = this%rhs(:, :, i_elm, :, i_rhs)
        if (treat_axis) call transform_projection_rhs_for_axis_element(this%node_list, this%element_list%element(i_elm), i_elm, rhs_elm, n_tor)

        do i=1,n_vertex_max

          inode = this%element_list%element(i_elm)%vertex(i)

          do j=1,n_degrees

            index_large_i = 2 * (this%node_list%node(inode)%index(j)-1) + 1 + i_start ! base index in the main matrix + rhs index

            my_rhs(index_large_i,1)   = my_rhs(index_large_i,1)   + rhs_elm(j, i, 1) !/ this%rhs_gather_time
            my_rhs(index_large_i+1,1) = 0.d0

            do in=2, n_tor, 2

              index_n = in / 2 + 1

              my_rhs(index_large_i,  index_n) = my_rhs(index_large_i,  index_n) + rhs_elm(j, i, in) !/ this%rhs_gather_time
              my_rhs(index_large_i+1,index_n) = my_rhs(index_large_i+1,index_n) + rhs_elm(j, i, in+1) !/ this%rhs_gather_time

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

            index_large_i = 2 * (this%node_list%node(inode)%index(j)-1) + 1 + i_start ! base index in the main matrix + rhs index

            my_rhs(index_large_i,1)   = my_rhs(index_large_i,1)   + this%rhs(j, i, i_elm, 1, i_rhs) !/ this%rhs_gather_time
            my_rhs(index_large_i+1,1) = 0.d0

            do in=2, n_tor, 2

              index_n = in / 2 + 1

              my_rhs(index_large_i,  index_n) = my_rhs(index_large_i,  index_n) + this%rhs(j, i, i_elm, in,   i_rhs) !/ this%rhs_gather_time
              my_rhs(index_large_i+1,index_n) = my_rhs(index_large_i+1,index_n) + this%rhs(j, i, i_elm, in+1, i_rhs) !/ this%rhs_gather_time

            enddo
          enddo

        enddo
      enddo
    enddo

    endif

    this%rhs_gather_time = 0.d0

    ! Reset the RHS for the next step
    if (allocated(this%rhs)) this%rhs = 0.d0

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

            index_large_i = 2*(this%node_list%node(inode)%index(j)-1) + 1 + i_start ! base index in the main matrix + rhs index

            my_rhs(index_large_i,1)   = my_rhs(index_large_i,1)   + rhs_elm(j, i, 1)
            my_rhs(index_large_i+1,1) = 0.

            do in=2, n_tor, 2

              index_n = in / 2 + 1
          
              my_rhs(index_large_i,  index_n) = my_rhs(index_large_i,  index_n) + rhs_elm(j, i, in)
              my_rhs(index_large_i+1,index_n) = my_rhs(index_large_i+1,index_n) + rhs_elm(j, i, in+1)
              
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

            index_large_i = 2*(this%node_list%node(inode)%index(j)-1) + 1 + i_start ! base index in the main matrix + rhs index

            my_rhs(index_large_i,1)   = my_rhs(index_large_i,1)   + this%rhs_f(j, i, i_elm, 1, i_rhs)
            my_rhs(index_large_i+1,1) = 0.

            do in=2, n_tor, 2

              index_n = in / 2 + 1

              my_rhs(index_large_i,  index_n) = my_rhs(index_large_i,  index_n) + this%rhs_f(j, i, i_elm, in,   i_rhs)
              my_rhs(index_large_i+1,index_n) = my_rhs(index_large_i+1,index_n) + this%rhs_f(j, i, i_elm, in+1, i_rhs)

            enddo

          enddo
        enddo

      enddo
    enddo

    endif

    ! Gather the RHS's to the root process
    ! results are gathered on the my_id_n=0 nodes
    call MPI_Reduce(my_rhs(:,1),this%rhs_vec%val,this%rhs_vec%n*this%rhs_vec%nrhs, MPI_REAL8, MPI_SUM, 0, this%mpi_comm_world, ierr)

    do in=2, n_tor, 2
      id_master_in_world = in/2 * this%m_mpi
      index_n = in/2 + 1
      call MPI_Reduce(my_rhs(:,index_n),this%rhs_vec%val,this%rhs_vec%n*this%rhs_vec%nrhs, MPI_REAL8, MPI_SUM, id_master_in_world, this%mpi_comm_world, ierr)
    enddo

    if ((this%my_id .eq. 0) .and. (this%do_zonal)) then   

      write(*,'(A,3e14.6)') 'check project :',maxval(this%rhs_vec%val(:)), maxval(this%scaling_integral_weights*this%integral_weights), &
                                              maxval(this%rhs_vec%val(:) - this%scaling_integral_weights * this%integral_weights)

      this%rhs_vec%val(1:this%rhs_vec%n) = this%rhs_vec%val(1:this%rhs_vec%n) - this%scaling_integral_weights * this%integral_weights(:)
    endif


    call ieee_get_halting_mode(IEEE_USUAL, halt)
    call ieee_set_halting_mode(IEEE_USUAL, [.false., .false., .false.])

    ! Compute the solution of Ax=B (B = RHSes)
    call solve_sparse_projection_system(this%a_mat, this%rhs_vec, this%solver)

    call ieee_set_halting_mode(IEEE_USUAL, halt)
    
    ! collect the solution of all the toroidal harmonics (ntor+1)/2 to my_id=0
    if (this%my_id_n .eq. 0) then

      n_loc_n = this%rhs_vec%n * this%rhs_vec%nrhs
    
      allocate(y_tmp(n_loc_n*(n_tor+1)))            ! allocate only on my_id=0???

      allocate(recv_counts(this%n_mpi/this%m_mpi))
      allocate(recv_disp(this%n_mpi/this%m_mpi))
      
      y_tmp = 0.d0

      recv_counts(1) = n_loc_n
      do i=2,(n_tor+1)/2
        recv_counts(i) = n_loc_n
      enddo

      recv_disp(1) = 0
      do i=2,(n_tor+1)/2
        recv_disp(i) = recv_disp(i-1) + recv_counts(i-1)
      enddo

      call mpi_gatherv(this%rhs_vec%val, this%rhs_vec%n * this%rhs_vec%nrhs, MPI_DOUBLE_PRECISION, &
                      y_tmp, recv_counts, recv_disp, MPI_DOUBLE_PRECISION, 0, this%mpi_comm_master,ierr)

    endif

    call MPI_BARRIER(this%mpi_comm_world, ierr)

    ! Write the solution to the node_list
    if (this%my_id .eq. 0) then

      do i_var=1,n_rhs+n_rhs_f
    
        found_nan = .false.
        
        do i=1,this%node_list%n_nodes

          if(treat_axis)then
          ! y_node(:,1:2): n=0 (and zonal/dummy) equation, y_node(:,i_tor+1:i_tor+2): harmonics i_tor, i_tor+1
          offset = 2*this%n_dof * this%rhs_vec%nrhs

          do k=1,n_degrees

            index = this%node_list%node(i)%index(k)

            i_glob1 = 2*(index-1) + 1 + 2*this%n_dof*(i_var-1)

            y_node(k,1) = y_tmp(i_glob1)
            y_node(k,2) = y_tmp(i_glob1+1)

            do i_tor=2,n_tor,2

              i_glob2 = 2*(index-1) + 1 + offset + 2*this%n_dof*(i_var-1) + (i_tor-2)*this%n_dof * this%rhs_vec%nrhs

              y_node(k,i_tor+1) = y_tmp(i_glob2)
              y_node(k,i_tor+2) = y_tmp(i_glob2+1)

            end do

          enddo    ! order

          ! The axis nodes share the new dofs, transform them back to the old ones of this node
          if (treat_axis .and. this%node_list%node(i)%axis_node) then
            do i_tor=1,n_tor+1
              call new_to_old_dofs_on_the_axis(this%node_list, i, y_node(1:4,i_tor), old_dofs)
              y_node(1:4,i_tor) = old_dofs
            enddo
          endif

          do k=1,n_degrees

            if (this%do_zonal) then
              this%node_list%node(i)%deltas(1,k,i_var) = y_node(k,1) + y_node(k,2) - this%node_list%node(i)%values(1,k, i_var)
              this%node_list%node(i)%deltas(1,k,2)     = y_node(k,2)               - this%node_list%node(i)%values(1,k,     2)

              this%node_list%node(i)%values(1,k,i_var) = y_node(k,1) + y_node(k,2)
              this%node_list%node(i)%values(1,k,2)     = y_node(k,2)
            else
              this%node_list%node(i)%deltas(1,k,i_var) = y_node(k,1) - this%node_list%node(i)%values(1,   k, i_var)
              this%node_list%node(i)%values(1,k,i_var) = y_node(k,1)
            endif

            do i_tor=2,n_tor,2

              this%node_list%node(i)%deltas(i_tor,  k,i_var) = y_node(k,i_tor+1) - this%node_list%node(i)%values(i_tor,   k, i_var)
              this%node_list%node(i)%deltas(i_tor+1,k,i_var) = y_node(k,i_tor+2) - this%node_list%node(i)%values(i_tor+1, k, i_var)

              this%node_list%node(i)%values(i_tor,  k,i_var) = y_node(k,i_tor+1)
              this%node_list%node(i)%values(i_tor+1,k,i_var) = y_node(k,i_tor+2)

            end do

          enddo    ! order

          else
          do k=1,n_degrees

            index = this%node_list%node(i)%index(k)

            i_glob1 = 2*(index-1) + 1 + 2*this%n_dof*(i_var-1)

            if (this%do_zonal) then
              this%node_list%node(i)%deltas(1,k,i_var) = y_tmp(i_glob1) + y_tmp(i_glob1+1) - this%node_list%node(i)%values(1,k, i_var)
              this%node_list%node(i)%deltas(1,k,2)     = y_tmp(i_glob1+1)                  - this%node_list%node(i)%values(1,k,     2)

              this%node_list%node(i)%values(1,k,i_var) = y_tmp(i_glob1) + y_tmp(i_glob1+1)
              this%node_list%node(i)%values(1,k,2)     = y_tmp(i_glob1+1)
            else
              this%node_list%node(i)%deltas(1,k,i_var) = y_tmp(i_glob1) - this%node_list%node(i)%values(1,   k, i_var)
              this%node_list%node(i)%values(1,k,i_var) = y_tmp(i_glob1)
            endif

            offset = 2*this%n_dof * this%rhs_vec%nrhs

            do i_tor=2,n_tor,2

              i_glob2 = 2*(index-1) + 1 + offset + 2*this%n_dof*(i_var-1) + (i_tor-2)*this%n_dof * this%rhs_vec%nrhs

              this%node_list%node(i)%deltas(i_tor,  k,i_var) = y_tmp(i_glob2)   - this%node_list%node(i)%values(i_tor,   k, i_var)
              this%node_list%node(i)%deltas(i_tor+1,k,i_var) = y_tmp(i_glob2+1) - this%node_list%node(i)%values(i_tor+1, k, i_var)

              this%node_list%node(i)%values(i_tor,  k,i_var) = y_tmp(i_glob2)
              this%node_list%node(i)%values(i_tor+1,k,i_var) = y_tmp(i_glob2+1)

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

  !> Project particles by weight onto the elements
  !> Saves output in node_list%values(1)
  !> The projection is done by solving
  !> $$\int [p(x) u(x) + \lambda p'(x) u'(x)] dV =
  !> \int \sum \delta(x_i-x) w_i u(x) dV $$
  !> where p(x) is in the bernstein representation, $u(x)$ are the test functions
  !> composed of two basis functions and $w_i$ is the particle weight.
  !> A smoothing factor lambda is included
  !> x is a vector (R,Z,phi) and dV is r dr dphi
  !> divide by 1 or 2pi on both sides (LHS gets 2pi for n=0 mode, 1pi for other modes)
  !>
  !> See also [project_particles] and [mod_elt_matrix] for reference of the integration method
  subroutine assemble_projection_matrix(node_list, element_list, n_tor_local, i_tor_local,           &
                              this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                              a_mat, filter, filter_hyper, filter_parallel,            &
                              skip_factorisation, apply_dirichlet_condition_in)
  use phys_module, only: treat_axis
  use data_structure
  implicit none
  type(type_node_list), intent(in) :: node_list
  type(type_element_list), intent(in) :: element_list
  integer, intent(in) :: n_tor_local, i_tor_local
  integer, intent(in) :: this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master
  type(type_SP_MATRIX) :: a_mat
  real*8, intent(in) :: filter, filter_hyper, filter_parallel
  logical, intent(in), optional :: skip_factorisation, apply_dirichlet_condition_in

  if (treat_axis) then
    call assemble_projection_matrix_axis(node_list, element_list, n_tor_local, i_tor_local, &
      this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master, a_mat, &
      filter, filter_hyper, filter_parallel, &
      skip_factorisation, apply_dirichlet_condition_in)
  else
    call assemble_projection_matrix_original(node_list, element_list, n_tor_local, i_tor_local, &
      this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master, a_mat, &
      filter, filter_hyper, filter_parallel, &
      skip_factorisation, apply_dirichlet_condition_in)
  endif
  end subroutine assemble_projection_matrix

  subroutine assemble_projection_matrix_n0(node_list, element_list, n_tor_local, i_tor_local,           &
                                  this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                                  a_mat, area, volume,                                     &
                                  filter, filter_hyper, filter_parallel,                       &
                                  integral_weights, skip_factorisation, do_zonal,              &
                                  apply_dirichlet_condition_in)
  use phys_module, only: treat_axis
  use data_structure
  implicit none
  type(type_node_list), intent(in) :: node_list
  type(type_element_list), intent(in) :: element_list
  integer, intent(in) :: n_tor_local, i_tor_local
  integer, intent(in) :: this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master
  type(type_SP_MATRIX) :: a_mat
  real*8, intent(in) :: filter, filter_hyper, filter_parallel
  logical, intent(in), optional :: skip_factorisation, apply_dirichlet_condition_in
  logical, intent(in), optional :: do_zonal
  real*8, intent(out) :: area, volume
  real*8, allocatable, intent(out) :: integral_weights(:)

  if (treat_axis) then
    call assemble_projection_matrix_n0_axis(node_list, element_list, n_tor_local, i_tor_local, &
      this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master, a_mat, &
      area, volume, filter, filter_hyper, filter_parallel, &
      integral_weights, skip_factorisation, do_zonal, apply_dirichlet_condition_in)
  else
    call assemble_projection_matrix_n0_original(node_list, element_list, n_tor_local, i_tor_local, &
      this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master, a_mat, &
      area, volume, filter, filter_hyper, filter_parallel, &
      integral_weights, skip_factorisation, do_zonal, apply_dirichlet_condition_in)
  endif
  end subroutine assemble_projection_matrix_n0

  ! Compile the legacy arithmetic separately to preserve the disabled-axis path.
#define PROJECTION_ASSEMBLE_NONZERO assemble_projection_matrix_original
#define PROJECTION_ASSEMBLE_ZERO assemble_projection_matrix_n0_original
#include "uncoupled_projection_assembly.h"
#undef PROJECTION_ASSEMBLE_NONZERO
#undef PROJECTION_ASSEMBLE_ZERO

#define PROJECTION_AXIS_BASIS
#define PROJECTION_ASSEMBLE_NONZERO assemble_projection_matrix_axis
#define PROJECTION_ASSEMBLE_ZERO assemble_projection_matrix_n0_axis
#include "uncoupled_projection_assembly.h"
#undef PROJECTION_ASSEMBLE_NONZERO
#undef PROJECTION_ASSEMBLE_ZERO
#undef PROJECTION_AXIS_BASIS

end module mod_uncoupled_projection
