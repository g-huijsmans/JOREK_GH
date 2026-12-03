! Shared source for the original and axis-aware assembly kernels.
! Keep the original kernel free of axis branches: tiny changes in compiler
! reassociation can be amplified by ill-conditioned filtered systems.
! PROJECTION_AXIS_BASIS selects basis transformation before quadrature products.
  subroutine PROJECTION_ASSEMBLE_NONZERO(node_list, element_list, n_tor_local, i_tor_local,           &
                              this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                              a_mat, filter, filter_hyper, filter_parallel,            &
                              skip_factorisation, apply_dirichlet_condition_in)
#ifdef PROJECTION_AXIS_BASIS
  use phys_module, only : F0, TWOPI, mode, fix_axis_nodes, treat_axis
#else
  use phys_module, only : F0, TWOPI, mode, fix_axis_nodes
#endif
  use data_structure
#ifdef PROJECTION_AXIS_BASIS
  use mod_axis_treatment, only: validate_projection_axis_mesh, transform_projection_basis_for_axis_element
#endif
  use basis_at_gaussian
  use mod_basisfunctions
  use mpi_mod
  use, intrinsic :: ieee_exceptions
  implicit none

  type (type_node_list), intent(in)    :: node_list !< A copy of the node list which will be used to save variables
  type (type_element_list), intent(in) :: element_list
  integer, intent(in)                  :: n_tor_local, i_tor_local
  integer, intent(in)                  :: this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master
  real*8, intent(in)                   :: filter
  real*8, intent(in)                   :: filter_hyper
  real*8, intent(in)                   :: filter_parallel
  logical, intent(in), optional        :: skip_factorisation
  logical,intent(in),optional          :: apply_dirichlet_condition_in

  type (type_element)      :: element
  type (type_node)         :: nodes(n_vertex_max)

  real*8, allocatable      :: ELM(:,:)
#ifdef PROJECTION_AXIS_BASIS
  real*8 :: axis_basis(n_degrees,n_vertex_max,6)
  logical :: axis_element
  integer :: first_axis_node
#endif
  real*8     :: wgauss2(n_gauss)
  real*8, dimension(n_gauss,n_gauss) :: x_g,   x_s,   x_t,   x_ss,   x_tt,   x_st
  real*8, dimension(n_gauss,n_gauss) :: y_g,   y_s,   y_t,   y_ss,   y_tt,   y_st
  real*8, dimension(n_gauss,n_gauss) :: psi_g, psi_s, psi_t, psi_ss, psi_tt, psi_st
  real*8     :: v, v_s, v_t, v_ss, v_st, v_tt, v_x, v_y, v_xx, v_yy, v_p
  real*8     :: p, p_s, p_t, p_ss, p_st, p_tt, p_x, p_y, p_xx, p_yy, p_p
  real*8     :: wst, area, volume, xjac, xjac_x, xjac_y, psi_x, psi_y
  real*8     :: Bgrad_p, Bgrad_v_star, BB2
  integer    :: i, j, k, l, m, in, im, ilarge, index_large_i, index_large_k, inode, knode
  integer    :: nz_AA, n_AA, nz_bnd, i_elm, index_ij, index_kl, im_index, in_index, index1
  integer    :: ms, mt, mp, my_id, my_id_n, my_id_master, ierr, MPI_COMM_MUMPS
  logical    :: apply_dirichlet_condition
  logical    :: do_facto

  type (type_SP_MATRIX) :: a_mat  !< Projection matrix
#ifdef PROJECTION_AXIS_BASIS

  call validate_projection_axis_mesh(node_list, element_list, first_axis_node)
#endif

  ! We need a separate communicator to be able to run multiple MUMPSes
  call MPI_Comm_dup(this_mpi_comm_n, MPI_COMM_MUMPS, ierr)
  a_mat%comm = MPI_COMM_MUMPS

  call MPI_COMM_RANK(this_mpi_comm_world,  my_id  , ierr)
  call MPI_COMM_RANK(a_mat%comm,           my_id_n, ierr)

  nz_AA = 4 * element_list%n_elements * (n_vertex_max * n_degrees)**2
  n_AA  = 2 * maxval(node_list%node(1:node_list%n_nodes)%index(4))

  apply_dirichlet_condition = .true.
  if(present(apply_dirichlet_condition_in)) apply_dirichlet_condition = apply_dirichlet_condition_in

  nz_bnd = 0
  if (apply_dirichlet_condition) then
    do i=1,node_list%n_nodes
      if (node_list%node(i)%boundary .eq. 1) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 2) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 3) nz_bnd = nz_bnd + 8
      if (node_list%node(i)%boundary .eq. 4) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 5) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 9) nz_bnd = nz_bnd + 8
    enddo
  endif
#ifdef PROJECTION_AXIS_BASIS

  if (first_axis_node > 0) nz_bnd = nz_bnd + 2
#endif

  ! Only perform the construction of the matrix on the host
  if (my_id_n .eq. 0) then

    allocate(ELM(2*n_vertex_max*n_degrees,2*n_vertex_max*n_degrees))

    ! Allocate space for elements

    allocate(  a_mat%val(nz_AA+nz_bnd),    a_mat%irn(nz_AA+nz_bnd),    a_mat%jcn(nz_AA+nz_bnd))

    a_mat%irn = 0
    a_mat%jcn = 0
    a_mat%val = 0.d0

    ! Copy wgauss into wgauss2 to get around gfortran not recognizing it as a shared
    ! thing https://groups.google.com/forum/#!topic/comp.lang.fortran/VKhoAm8m9KE
    wgauss2 = wgauss

    write(*,*) '**************************************************'
    write(*,'(A,i2,A)') ' * constructing particle projection matrix (n=',mode(i_tor_local),') *'
    write(*,*) '**************************************************'
    write(*,*) ' n_AA = ',n_AA, n_tor_local
    write(*,'(2i3,A,3e12.4)') my_id,my_id_n,'  filters       ',filter, filter_hyper, filter_parallel

    if (apply_dirichlet_condition) write(*,*) 'applying Dirichlet conditions'

    !$omp parallel do default(none) &
    !$omp shared(element_list, node_list, n_tor_local, i_tor_local,                       &
    !$omp        H, H_s, H_t, H_ss, H_st, H_tt, Hz, Hz_p, a_mat, wgauss2,                 &
#ifdef PROJECTION_AXIS_BASIS
    !$omp        filter, filter_hyper, filter_parallel, F0, fix_axis_nodes, treat_axis, my_id_master) &
    !$omp private(ELM, axis_basis, axis_element, i_elm, element, i, j, k, l, ms, mt, in, im, mp,           &
#else
    !$omp        filter, filter_hyper, filter_parallel, F0, fix_axis_nodes, my_id_master) &
    !$omp private(ELM, i_elm, element, i, j, k, l, ms, mt, in, im, mp,           &
#endif
    !$omp         x_g, x_s, x_t, x_ss, x_st, x_tt,                                      &
    !$omp         y_g, y_s, y_t, y_ss, y_st, y_tt,                                      &
    !$omp         psi_g, psi_s, psi_t, psi_ss, psi_tt, psi_st,                          &
    !$omp         v, v_s, v_t, v_ss, v_st, v_tt, v_x, v_y, v_xx, v_yy, v_p,             &
    !$omp         p, p_s, p_t, p_ss, p_st, p_tt, p_x, p_y, p_xx, p_yy, p_p,             &
    !$omp         wst, xjac, xjac_x, xjac_y, psi_x, psi_y, BB2, Bgrad_p, Bgrad_v_star,  &
    !$omp         index_ij, index_kl, ilarge, in_index, im_index,                       &
    !$omp         inode, index_large_i, knode, index_large_k)                           &
    !$omp firstprivate(nodes)                                                           &
    !$omp schedule(static)
    do i_elm=1,element_list%n_elements

      ELM = 0.d0

      element = element_list%element(i_elm)
      do m=1,n_vertex_max
        call make_deep_copy_node(node_list%node(element%vertex(m)), nodes(m))
      enddo
#ifdef PROJECTION_AXIS_BASIS

      axis_element=treat_axis.and.any(nodes(:)%axis_node)
#endif

      ! Set up gauss points in this element
      x_g = 0.d0;   x_s = 0.d0;   x_t = 0.d0;   x_ss = 0.d0;   x_st = 0.d0;   x_tt = 0.d0
      y_g = 0.d0;   y_s = 0.d0;   y_t = 0.d0;   y_ss = 0.d0;   y_st = 0.d0;   y_tt = 0.d0
      psi_g = 0.d0; psi_s = 0.d0; psi_t = 0.d0; psi_ss = 0.d0; psi_st = 0.d0; psi_tt = 0.d0

      do i=1,n_vertex_max
        do j=1,n_degrees
          do ms=1, n_gauss
            do mt=1, n_gauss
              x_g(ms,mt)  = x_g(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
              x_s(ms,mt)  = x_s(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
              x_t(ms,mt)  = x_t(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)

              x_ss(ms,mt) = x_ss(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
              x_st(ms,mt) = x_st(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
              x_tt(ms,mt) = x_tt(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)

              y_g(ms,mt)  = y_g(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H(i,j,ms,mt)
              y_s(ms,mt)  = y_s(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_s(i,j,ms,mt)
              y_t(ms,mt)  = y_t(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_t(i,j,ms,mt)

              y_ss(ms,mt) = y_ss(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_ss(i,j,ms,mt)
              y_st(ms,mt) = y_st(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_st(i,j,ms,mt)
              y_tt(ms,mt) = y_tt(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_tt(i,j,ms,mt)

              psi_g(ms,mt)  = psi_g(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
              psi_s(ms,mt)  = psi_s(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
              psi_t(ms,mt)  = psi_t(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)

              psi_ss(ms,mt) = psi_ss(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
              psi_st(ms,mt) = psi_st(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
              psi_tt(ms,mt) = psi_tt(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)
            enddo
          enddo
        enddo
      enddo

      do ms=1, n_gauss
        do mt=1, n_gauss

#ifdef PROJECTION_AXIS_BASIS
          if(axis_element)then
            do i=1,n_vertex_max
              do j=1,n_degrees
                axis_basis(j,i,:)=[H(i,j,ms,mt),H_s(i,j,ms,mt),H_t(i,j,ms,mt), &
                     H_ss(i,j,ms,mt),H_tt(i,j,ms,mt),H_st(i,j,ms,mt)]*element%size(i,j)
              enddo
            enddo
            call transform_projection_basis_for_axis_element(node_list, element, i_elm, axis_basis, 6)
          endif

#endif
          wst = wgauss2(ms)*wgauss2(mt)
          xjac =  x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)

          xjac_x  = (x_ss(ms,mt)*y_t(ms,mt)**2 - y_ss(ms,mt)*x_t(ms,mt)*y_t(ms,mt) - 2.d0*x_st(ms,mt)*y_s(ms,mt)*y_t(ms,mt)   &
                  + y_st(ms,mt)*(x_s(ms,mt)*y_t(ms,mt) + x_t(ms,mt)*y_s(ms,mt))                                               &
                  + x_tt(ms,mt)*y_s(ms,mt)**2 - y_tt(ms,mt)*x_s(ms,mt)*y_s(ms,mt)) / xjac

          xjac_y  = (y_tt(ms,mt)*x_s(ms,mt)**2 - x_tt(ms,mt)*y_s(ms,mt)*x_s(ms,mt) - 2.d0*y_st(ms,mt)*x_t(ms,mt)*x_s(ms,mt)   &
                  + x_st(ms,mt)*(y_t(ms,mt)*x_s(ms,mt) + y_s(ms,mt)*x_t(ms,mt))                                               &
                  + y_ss(ms,mt)*x_t(ms,mt)**2 - x_ss(ms,mt)*y_t(ms,mt)*x_t(ms,mt)) / xjac

          psi_x = (  y_t(ms,mt) * psi_s(ms,mt) - y_s(ms,mt) * psi_t(ms,mt)) / xjac
          psi_y = (- x_t(ms,mt) * psi_s(ms,mt) + x_s(ms,mt) * psi_t(ms,mt)) / xjac

          BB2 = 1.d0
          if (filter_parallel .gt. 0.d0) BB2 = (F0*F0 + psi_x * psi_x + psi_y * psi_y )/x_g(ms,mt)**2

          do mp = 1, n_plane

            do i=1,n_vertex_max
              do j=1,n_degrees

                do im = 1, n_tor_local

                  im_index = i_tor_local + im - 1   ! i_tor_local is the starting index in HZ

                  index_ij = 2*n_degrees*(i-1) + 2 * (j-1) + im   ! index in the ELM matrix

                  v    = H(i,j,ms,mt)    * element%size(i,j) * HZ(im_index,mp)
                  v_s  = H_s(i,j,ms,mt)  * element%size(i,j) * HZ(im_index,mp)
                  v_t  = H_t(i,j,ms,mt)  * element%size(i,j) * HZ(im_index,mp)
                  v_p  = H(i,j,ms,mt)    * element%size(i,j) * HZ_p(im_index,mp)

                  v_ss = H_ss(i,j,ms,mt) * element%size(i,j) * HZ(im_index,mp)
                  v_tt = H_tt(i,j,ms,mt) * element%size(i,j) * HZ(im_index,mp)
                  v_st = H_st(i,j,ms,mt) * element%size(i,j) * HZ(im_index,mp)

#ifdef PROJECTION_AXIS_BASIS
                  if(axis_element)then
                    v=axis_basis(j,i,1) * HZ(im_index,mp)
                    v_s=axis_basis(j,i,2) * HZ(im_index,mp)
                    v_t=axis_basis(j,i,3) * HZ(im_index,mp)
                    v_ss=axis_basis(j,i,4) * HZ(im_index,mp)
                    v_tt=axis_basis(j,i,5) * HZ(im_index,mp)
                    v_st=axis_basis(j,i,6) * HZ(im_index,mp)
                    v_p=axis_basis(j,i,1)*HZ_p(im_index,mp)
                  endif

#endif
                  v_x = (  y_t(ms,mt) * v_s - y_s(ms,mt) * v_t) / xjac
                  v_y = (- x_t(ms,mt) * v_s + x_s(ms,mt) * v_t) / xjac

                  v_xx = (v_ss * y_t(ms,mt)**2 - 2.d0*v_st * y_s(ms,mt)*y_t(ms,mt) + v_tt * y_s(ms,mt)**2  &
                      + v_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                          &
                      + v_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) )  / xjac**2             &
                      - xjac_x * (v_s * y_t(ms,mt) - v_t * y_s(ms,mt)) / xjac**2

                  v_yy = (v_ss * x_t(ms,mt)**2 - 2.d0*v_st * x_s(ms,mt)*x_t(ms,mt) + v_tt * x_s(ms,mt)**2  &
                      + v_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                          &
                      + v_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) )     / xjac**2          &
                      - xjac_y * (- v_s * x_t(ms,mt) + v_t * x_s(ms,mt) ) / xjac**2


                  Bgrad_v_star = 0.d0
                  if (filter_parallel .gt. 0.d0) Bgrad_v_star = ( F0 / x_g(ms,mt) * v_p  +  v_x  * psi_y - v_y  * psi_x ) / x_g(ms,mt)


                  do k=1,n_vertex_max
                    do l=1,n_degrees

                      do in = 1, n_tor_local

                        in_index = i_tor_local + in - 1

                        index_kl = 2*n_degrees*(k-1) + 2 * (l-1) + in   ! index in the ELM matrix

                        p   = h(k,l,ms,mt)     * element%size(k,l) * HZ(in_index,mp)
                        p_s = h_s(k,l,ms,mt)   * element%size(k,l) * HZ(in_index,mp)
                        p_t = h_t(k,l,ms,mt)   * element%size(k,l) * HZ(in_index,mp)
                        p_p = h(k,l,ms,mt)     * element%size(k,l) * HZ_p(in_index,mp)

                        p_ss = h_ss(k,l,ms,mt) * element%size(k,l) * HZ(in_index,mp)
                        p_tt = h_tt(k,l,ms,mt) * element%size(k,l) * HZ(in_index,mp)
                        p_st = h_st(k,l,ms,mt) * element%size(k,l) * HZ(in_index,mp)

#ifdef PROJECTION_AXIS_BASIS
                        if(axis_element)then
                          p=axis_basis(l,k,1) * HZ(in_index,mp)
                          p_s=axis_basis(l,k,2) * HZ(in_index,mp)
                          p_t=axis_basis(l,k,3) * HZ(in_index,mp)
                          p_ss=axis_basis(l,k,4) * HZ(in_index,mp)
                          p_tt=axis_basis(l,k,5) * HZ(in_index,mp)
                          p_st=axis_basis(l,k,6) * HZ(in_index,mp)
                          p_p=axis_basis(l,k,1)*HZ_p(in_index,mp)
                        endif

#endif
                        p_x = (  y_t(ms,mt) * p_s - y_s(ms,mt) * p_t) / xjac
                        p_y = (- x_t(ms,mt) * p_s + x_s(ms,mt) * p_t) / xjac

                        p_xx = (p_ss * y_t(ms,mt)**2 - 2.d0*p_st * y_s(ms,mt)*y_t(ms,mt) + p_tt * y_s(ms,mt)**2  &
                            + p_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                          &
                            + p_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) )  / xjac**2             &
                            - xjac_x * (p_s * y_t(ms,mt) - p_t * y_s(ms,mt)) / xjac**2

                        p_yy = (p_ss * x_t(ms,mt)**2 - 2.d0*p_st * x_s(ms,mt)*x_t(ms,mt) + p_tt * x_s(ms,mt)**2  &
                            + p_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                          &
                            + p_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) )     / xjac**2          &
                            - xjac_y * (- p_s * x_t(ms,mt) + p_t * x_s(ms,mt) ) / xjac**2

                        Bgrad_p = 0.d0
                        if (filter_parallel .gt. 0.d0) Bgrad_p = ( F0 / x_g(ms,mt) * p_p +  p_x * psi_y - p_y * psi_x ) / x_g(ms,mt)

                        ELM(index_ij,index_kl) = ELM(index_ij,index_kl) &

                                              + p * v * xjac * x_g(ms,mt) * wst &

                                              + filter          * (p_x * v_x + p_y * v_y) * xjac * x_g(ms,mt) * wst &

                                              + filter_hyper    * (v_xx + v_x/x_g(ms,mt) + v_yy)*(p_xx + p_x/x_g(ms,mt) + p_yy) * xjac * x_g(ms,mt) * wst &

                                              + filter_parallel * Bgrad_v_star * Bgrad_p / BB2 * xjac * x_g(ms,mt) * wst
                      enddo
                    enddo
                  enddo
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
#ifdef PROJECTION_AXIS_BASIS

      ! Axis basis and integration functional were transformed before quadrature.
#endif

      ! Save contribution of this element in MUMPS format
      do i=1,n_vertex_max

        inode = element_list%element(i_elm)%vertex(i)

        do j=1,n_degrees

          do im =1, n_tor_local

            index_ij = 2*n_degrees*(i-1) + 2 * (j-1) + im   ! index in the ELM matrix

            index_large_i = 2*(node_list%node(inode)%index(j)-1) + im   ! base index in the main matrix

            do k=1,n_vertex_max

              knode = element_list%element(i_elm)%vertex(k)

              do l=1,n_degrees

                do in =1, n_tor_local

                  index_kl = 2*n_degrees*(k-1) + 2 * (l-1) + in   ! index in the ELM matrix

                  index_large_k = 2*(node_list%node(knode)%index(l)-1) + in   ! base index in the main matrix

                ! Explicitly calculate the index

                  ilarge = in + 2*(l-1) + 2*(k-1)*n_degrees      &

                        + 2*(im-1)* n_vertex_max*n_degrees       &

                        + 4*(j-1) * n_vertex_max*n_degrees       &

                        + 4*(i-1) * n_vertex_max*n_degrees**2    &

                        + 4*(i_elm-1)*((n_vertex_max*n_degrees)**2 )


    !$omp critical
                  a_mat%irn(ilarge)     = index_large_i
                  a_mat%jcn(ilarge)     = index_large_k

                  if( fix_axis_nodes .and.  (node_list%node(inode)%axis_node .and. (j .eq. 3 .or. j .eq. 4)) &
                    .and. (index_large_i .eq. index_large_k) ) then
                      a_mat%val(ilarge)   = 1.d12
                  else
                      a_mat%val(ilarge)     = ELM(index_ij,index_kl) * TWOPI / real(n_plane,8)
                  endif
    !$omp end critical

                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      do m=1,n_vertex_max
        call dealloc_node(nodes(m))
      enddo
    enddo
    !$omp end parallel do
    ilarge = nz_AA

    if (apply_dirichlet_condition) then

      do i=1,node_list%n_nodes

        if ((node_list%node(i)%boundary .eq. 2) .or. (node_list%node(i)%boundary .eq. 3) .or. &
            (node_list%node(i)%boundary .eq. 5) .or. (node_list%node(i)%boundary .eq. 9)) then

          do j=1,3,2             ! order
            do k=1,2             ! variables

              index1 = node_list%node(i)%index(j)

              ilarge = ilarge + 1

              a_mat%irn(ilarge)     = 2*(index1-1) + k
              a_mat%jcn(ilarge)     = 2*(index1-1) + k
              a_mat%val(ilarge)     = 1.d12
            enddo
          enddo

        elseif ((node_list%node(i)%boundary .eq. 1) .or. (node_list%node(i)%boundary .eq. 3) .or. &
                (node_list%node(i)%boundary .eq. 4) .or. (node_list%node(i)%boundary .eq. 9)) then

          do j=1,2               ! order
            do k=1,2             ! variables

              index1 = node_list%node(i)%index(j)

              ilarge = ilarge + 1

              a_mat%irn(ilarge)     = 2*(index1-1) + k
              a_mat%jcn(ilarge)     = 2*(index1-1) + k
              a_mat%val(ilarge)     = 1.d12
            enddo
          enddo

        endif
      enddo

    endif

#ifdef PROJECTION_AXIS_BASIS
    ! The shared inactive equation needs one penalty per equation channel.
    if (first_axis_node > 0) then
      index1 = node_list%node(first_axis_node)%index(4)
      do k = 1, 2
        ilarge = ilarge + 1
        a_mat%irn(ilarge) = 2*(index1-1) + k
        a_mat%jcn(ilarge) = 2*(index1-1) + k
        a_mat%val(ilarge) = 1.d12
      enddo
    endif

#endif
    nz_AA = ilarge

    a_mat%ng  = n_AA
    a_mat%nnz = nz_AA

  end if

  ! MPI broadcast the ng and nnz
  call MPI_Bcast(a_mat%ng, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)
  call MPI_Bcast(a_mat%nnz, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)

  end subroutine PROJECTION_ASSEMBLE_NONZERO


  subroutine PROJECTION_ASSEMBLE_ZERO(node_list, element_list, n_tor_local, i_tor_local,           &
                                  this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master,  &
                                  a_mat, area, volume,                                     &
                                  filter, filter_hyper, filter_parallel,                       &
                                  integral_weights, skip_factorisation, do_zonal,              &
                                  apply_dirichlet_condition_in)
#ifdef PROJECTION_AXIS_BASIS
  use phys_module, only : F0, TWOPI, fix_axis_nodes, treat_axis
#else
  use phys_module, only : F0, TWOPI, fix_axis_nodes
#endif
  use data_structure
#ifdef PROJECTION_AXIS_BASIS
  use mod_axis_treatment, only: validate_projection_axis_mesh, transform_projection_basis_for_axis_element
#endif
  use basis_at_gaussian
  use mod_basisfunctions
  use mpi_mod
  use, intrinsic :: ieee_exceptions
  implicit none

  type (type_node_list), intent(in)    :: node_list !< A copy of the node list which will be used to save variables
  type (type_element_list), intent(in) :: element_list
  integer, intent(in)                  :: n_tor_local, i_tor_local
  integer, intent(in)                  :: this_mpi_comm_world, this_mpi_comm_n, this_mpi_comm_master
  real*8, intent(in)                   :: filter
  real*8, intent(in)                   :: filter_hyper
  real*8, intent(in)                   :: filter_parallel
  logical, intent(in), optional        :: do_zonal
  logical, intent(in), optional        :: skip_factorisation
  logical, intent(in), optional        :: apply_dirichlet_condition_in
  real*8, intent(out), dimension(:), allocatable :: integral_weights !< these will be filled with the volume of each basis function
  real*8, intent(out)                  :: area, volume
  type (type_element)      :: element
  type (type_node)         :: nodes(n_vertex_max)

  real*8, allocatable      :: ELM(:,:)
#ifdef PROJECTION_AXIS_BASIS
  real*8 :: axis_basis(n_degrees,n_vertex_max,6)
  logical :: axis_element
  integer :: first_axis_node
#endif
  real*8     :: wgauss2(n_gauss)
  real*8, dimension(n_gauss,n_gauss) :: x_g,   x_s,   x_t,   x_ss,   x_tt,   x_st
  real*8, dimension(n_gauss,n_gauss) :: y_g,   y_s,   y_t,   y_ss,   y_tt,   y_st
  real*8, dimension(n_gauss,n_gauss) :: psi_g, psi_s, psi_t, psi_ss, psi_tt, psi_st
  real*8     :: v, v_s, v_t, v_ss, v_st, v_tt, v_x, v_y, v_xx, v_yy, v_p
  real*8     :: p, p_s, p_t, p_ss, p_st, p_tt, p_x, p_y, p_xx, p_yy, p_p
  real*8     :: wst, xjac, xjac_x, xjac_y, psi_x, psi_y
  real*8     :: Bgrad_p, Bgrad_v_star, BB2
  real*8     :: filter_n0, filter_hyper_n0, filter_parallel_n0, zonal_factor
  integer    :: i, j, k, l, m, in, im, ilarge, index_large_i, index_large_k, inode, knode
  integer    :: nz_AA, n_AA, nz_bnd, i_elm, index_ij, index_kl, im_index, in_index, index1, index2, index_rhs
  integer    :: ms, mt, mp, my_id, my_id_n, my_id_master, ierr, MPI_COMM_MUMPS
  logical    :: halt(size(IEEE_USUAL,1)), do_facto
  logical    :: apply_dirichlet_condition, apply_zonal
  real*8, dimension(n_vertex_max,n_degrees) :: basisfunction_volume

  type (type_SP_MATRIX) :: a_mat  !< Projection matrix
#ifdef PROJECTION_AXIS_BASIS

  call validate_projection_axis_mesh(node_list, element_list, first_axis_node)
#endif

  ! We need a separate communicator to be able to run multiple MUMPSes
  call MPI_Comm_dup(this_mpi_comm_n, MPI_COMM_MUMPS, ierr)
  a_mat%comm = MPI_COMM_MUMPS

  call MPI_COMM_RANK(this_mpi_comm_world,  my_id  , ierr)
  call MPI_COMM_RANK(a_mat%comm,           my_id_n, ierr)

  apply_zonal = .false.
  if (present(do_zonal)) apply_zonal = do_zonal

  apply_dirichlet_condition = .true.
  if (present(apply_dirichlet_condition_in)) apply_dirichlet_condition = apply_dirichlet_condition_in
  if (apply_zonal)  apply_dirichlet_condition = .true.


  nz_AA = 4 * element_list%n_elements * (n_vertex_max * n_degrees)**2
  n_AA =  2 * maxval(node_list%node(1:node_list%n_nodes)%index(4))

  nz_bnd = 0
  if (apply_dirichlet_condition) then
    do i=1,node_list%n_nodes
      if (node_list%node(i)%boundary .eq. 1) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 2) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 3) nz_bnd = nz_bnd + 8
      if (node_list%node(i)%boundary .eq. 4) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 5) nz_bnd = nz_bnd + 4
      if (node_list%node(i)%boundary .eq. 9) nz_bnd = nz_bnd + 8
    enddo
  endif
#ifdef PROJECTION_AXIS_BASIS

  if (first_axis_node > 0) nz_bnd = nz_bnd + 2
#endif

  ! Only perform the construction of the matrix on the host
  if (my_id_n .eq. 0) then

      allocate(ELM(2*n_vertex_max*n_degrees,2*n_vertex_max*n_degrees))
      allocate(a_mat%val(nz_AA+nz_bnd),a_mat%irn(nz_AA+nz_bnd),a_mat%jcn(nz_AA+nz_bnd))

      a_mat%irn     = 0
      a_mat%jcn     = 0
      a_mat%val     = 0.d0

      allocate(integral_weights(n_AA))

      integral_weights = 0.d0

      ! Copy wgauss into wgauss2 to get around gfortran not recognizing it as a shared
      ! thing https://groups.google.com/forum/#!topic/comp.lang.fortran/VKhoAm8m9KE
      wgauss2 = wgauss

      area   = 0.
      volume = 0.

      filter_n0             = filter
      filter_hyper_n0       = filter_hyper
      filter_parallel_n0    = filter_parallel
      zonal_factor          = 1.d0

      write(*,*) '*************************************************'
      write(*,*) '* constructing particle projection matrix (n=0) *'
      write(*,*) '*************************************************'
      write(*,*)  ' n_AA = ',n_AA
      write(*,'(2I3,A,3e12.4)') my_id, my_id_n,'  filters (n=0) : ',filter_n0, filter_hyper_n0, filter_parallel_n0

      if (apply_zonal)               write(*,*) 'using n=0 zonal flow equations'
      if (apply_dirichlet_condition) write(*,*) 'applying Dirichlet conditions'

    !$omp parallel do default(none) &
    !$omp shared(element_list, node_list, n_tor_local, i_tor_local,                       &
    !$omp        apply_dirichlet_condition, zonal_factor, apply_zonal,                    &
    !$omp        H, H_s, H_t, H_ss, H_st, H_tt, Hz, Hz_p, a_mat, wgauss2,                 &
    !$omp        filter_n0, filter_hyper_n0, filter_parallel_n0, integral_weights, F0,    &
#ifdef PROJECTION_AXIS_BASIS
    !$omp        fix_axis_nodes, treat_axis, my_id_master)                                            &
    !$omp private(ELM, axis_basis, axis_element, i_elm, element, i, j, k, l, ms, mt, in, im, mp,                    &
#else
    !$omp        fix_axis_nodes, my_id_master)                                            &
    !$omp private(ELM, i_elm, element, i, j, k, l, ms, mt, in, im, mp,                    &
#endif
    !$omp         x_g, x_s, x_t, x_ss, x_st, x_tt,                                        &
    !$omp         y_g, y_s, y_t, y_ss, y_st, y_tt,                                        &
    !$omp         psi_g, psi_s, psi_t, psi_ss, psi_tt, psi_st,                            &
    !$omp         v, v_s, v_t, v_ss, v_st, v_tt, v_x, v_y, v_xx, v_yy, v_p,               &
    !$omp         p, p_s, p_t, p_ss, p_st, p_tt, p_x, p_y, p_xx, p_yy, p_p,               &
    !$omp         wst, xjac, xjac_x, xjac_y, psi_x, psi_y, BB2, Bgrad_p, Bgrad_v_star,    &
    !$omp         index_ij, index_kl, ilarge, in_index, im_index, basisfunction_volume,   &
    !$omp         inode, index_large_i, knode, index_large_k, index_rhs)                  &
    !$omp firstprivate(nodes)                                                             &
    !$omp reduction(+:area,volume) schedule(static)
    do i_elm=1,element_list%n_elements

      ELM = 0.d0

      element = element_list%element(i_elm)
      do m=1,n_vertex_max
        call make_deep_copy_node(node_list%node(element%vertex(m)), nodes(m))
      enddo
#ifdef PROJECTION_AXIS_BASIS

      axis_element=treat_axis.and.any(nodes(:)%axis_node)
#endif

      ! Set up gauss points in this element
      x_g = 0.d0;   x_s = 0.d0;   x_t = 0.d0;   x_ss = 0.d0;   x_st = 0.d0;   x_tt = 0.d0
      y_g = 0.d0;   y_s = 0.d0;   y_t = 0.d0;   y_ss = 0.d0;   y_st = 0.d0;   y_tt = 0.d0
      psi_g = 0.d0; psi_s = 0.d0; psi_t = 0.d0; psi_ss = 0.d0; psi_st = 0.d0; psi_tt = 0.d0

      do i=1,n_vertex_max
        do j=1,n_degrees
          do ms=1, n_gauss
            do mt=1, n_gauss
              x_g(ms,mt)  = x_g(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
              x_s(ms,mt)  = x_s(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
              x_t(ms,mt)  = x_t(ms,mt)  + nodes(i)%x(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)

              x_ss(ms,mt) = x_ss(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
              x_st(ms,mt) = x_st(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
              x_tt(ms,mt) = x_tt(ms,mt) + nodes(i)%x(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)

              y_g(ms,mt)  = y_g(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H(i,j,ms,mt)
              y_s(ms,mt)  = y_s(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_s(i,j,ms,mt)
              y_t(ms,mt)  = y_t(ms,mt)  + nodes(i)%x(1,j,2) * element%size(i,j) * H_t(i,j,ms,mt)

              y_ss(ms,mt) = y_ss(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_ss(i,j,ms,mt)
              y_st(ms,mt) = y_st(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_st(i,j,ms,mt)
              y_tt(ms,mt) = y_tt(ms,mt) + nodes(i)%x(1,j,2) * element%size(i,j) * H_tt(i,j,ms,mt)

              psi_g(ms,mt)  = psi_g(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H(i,j,ms,mt)
              psi_s(ms,mt)  = psi_s(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H_s(i,j,ms,mt)
              psi_t(ms,mt)  = psi_t(ms,mt)  + nodes(i)%values(1,j,1) * element%size(i,j) * H_t(i,j,ms,mt)

              psi_ss(ms,mt) = psi_ss(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_ss(i,j,ms,mt)
              psi_st(ms,mt) = psi_st(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_st(i,j,ms,mt)
              psi_tt(ms,mt) = psi_tt(ms,mt) + nodes(i)%values(1,j,1) * element%size(i,j) * H_tt(i,j,ms,mt)

            enddo
          enddo
        enddo
      enddo

      basisfunction_volume = 0.d0

      do ms=1, n_gauss
        do mt=1, n_gauss

#ifdef PROJECTION_AXIS_BASIS
          if(axis_element)then
            do i=1,n_vertex_max
              do j=1,n_degrees
                axis_basis(j,i,:)=[H(i,j,ms,mt),H_s(i,j,ms,mt),H_t(i,j,ms,mt), &
                     H_ss(i,j,ms,mt),H_tt(i,j,ms,mt),H_st(i,j,ms,mt)]*element%size(i,j)
              enddo
            enddo
            call transform_projection_basis_for_axis_element(node_list, element, i_elm, axis_basis, 6)
          endif

#endif
          wst = wgauss2(ms)*wgauss2(mt)
          xjac =  x_s(ms,mt)*y_t(ms,mt) - x_t(ms,mt)*y_s(ms,mt)

          xjac_x  = (x_ss(ms,mt)*y_t(ms,mt)**2 - y_ss(ms,mt)*x_t(ms,mt)*y_t(ms,mt) - 2.d0*x_st(ms,mt)*y_s(ms,mt)*y_t(ms,mt)   &
                  + y_st(ms,mt)*(x_s(ms,mt)*y_t(ms,mt) + x_t(ms,mt)*y_s(ms,mt))                                               &
                  + x_tt(ms,mt)*y_s(ms,mt)**2 - y_tt(ms,mt)*x_s(ms,mt)*y_s(ms,mt)) / xjac

          xjac_y  = (y_tt(ms,mt)*x_s(ms,mt)**2 - x_tt(ms,mt)*y_s(ms,mt)*x_s(ms,mt) - 2.d0*y_st(ms,mt)*x_t(ms,mt)*x_s(ms,mt)   &
                  + x_st(ms,mt)*(y_t(ms,mt)*x_s(ms,mt) + y_s(ms,mt)*x_t(ms,mt))                                               &
                  + y_ss(ms,mt)*x_t(ms,mt)**2 - x_ss(ms,mt)*y_t(ms,mt)*x_t(ms,mt)) / xjac

          psi_x = (  y_t(ms,mt) * psi_s(ms,mt) - y_s(ms,mt) * psi_t(ms,mt)) / xjac
          psi_y = (- x_t(ms,mt) * psi_s(ms,mt) + x_s(ms,mt) * psi_t(ms,mt)) / xjac

          BB2 = 1.d0
          if (filter_parallel_n0 .gt. 0.d0) BB2 = (F0*F0 + psi_x * psi_x + psi_y * psi_y )/x_g(ms,mt)**2

          area   = area   + xjac * wst
          volume = volume + TWOPI * x_g(ms,mt) * xjac * wst

          do i=1,n_vertex_max
            do j=1,n_degrees

              index_ij = 2*n_degrees*(i-1) + 2*(j-1) + 1   ! index in the ELM matrix

              v    = H(i,j,ms,mt)    * element%size(i,j)
              v_s  = H_s(i,j,ms,mt)  * element%size(i,j)
              v_t  = H_t(i,j,ms,mt)  * element%size(i,j)
              v_p  = 0.d0

              v_ss = H_ss(i,j,ms,mt) * element%size(i,j)
              v_tt = H_tt(i,j,ms,mt) * element%size(i,j)
              v_st = H_st(i,j,ms,mt) * element%size(i,j)

#ifdef PROJECTION_AXIS_BASIS
              if(axis_element)then
                v=axis_basis(j,i,1)
                v_s=axis_basis(j,i,2)
                v_t=axis_basis(j,i,3)
                v_ss=axis_basis(j,i,4)
                v_tt=axis_basis(j,i,5)
                v_st=axis_basis(j,i,6)
              endif

#endif
              v_x = (  y_t(ms,mt) * v_s - y_s(ms,mt) * v_t) / xjac
              v_y = (- x_t(ms,mt) * v_s + x_s(ms,mt) * v_t) / xjac

              v_xx = (v_ss * y_t(ms,mt)**2 - 2.d0*v_st * y_s(ms,mt)*y_t(ms,mt) + v_tt * y_s(ms,mt)**2  &
                  + v_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                          &
                  + v_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) )  / xjac**2             &
                  - xjac_x * (v_s * y_t(ms,mt) - v_t * y_s(ms,mt)) / xjac**2

              v_yy = (v_ss * x_t(ms,mt)**2 - 2.d0*v_st * x_s(ms,mt)*x_t(ms,mt) + v_tt * x_s(ms,mt)**2  &
                  + v_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                          &
                  + v_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) )     / xjac**2          &
                  - xjac_y * (- v_s * x_t(ms,mt) + v_t * x_s(ms,mt) ) / xjac**2

              Bgrad_v_star = 0.d0
              if (filter_parallel_n0 .gt. 0.d0) Bgrad_v_star = ( F0 / x_g(ms,mt) * v_p  +  v_x  * psi_y - v_y  * psi_x ) / x_g(ms,mt)

              basisfunction_volume(i,j) = basisfunction_volume(i,j) +  v * TWOPI * x_g(ms,mt) * xjac * wst

              do k=1,n_vertex_max
                do l=1,n_degrees

                  index_kl = 2*n_degrees*(k-1) + 2*(l-1) + 1   ! index in the ELM matrix

                  p   = h(k,l,ms,mt)     * element%size(k,l)
                  p_s = h_s(k,l,ms,mt)   * element%size(k,l)
                  p_t = h_t(k,l,ms,mt)   * element%size(k,l)
                  p_p = 0.d0

                  p_ss = h_ss(k,l,ms,mt) * element%size(k,l)
                  p_tt = h_tt(k,l,ms,mt) * element%size(k,l)
                  p_st = h_st(k,l,ms,mt) * element%size(k,l)
#ifdef PROJECTION_AXIS_BASIS

                  if(axis_element)then
                    p=axis_basis(l,k,1)
                    p_s=axis_basis(l,k,2)
                    p_t=axis_basis(l,k,3)
                    p_ss=axis_basis(l,k,4)
                    p_tt=axis_basis(l,k,5)
                    p_st=axis_basis(l,k,6)
                  endif
#endif

                  p_x = (  y_t(ms,mt) * p_s - y_s(ms,mt) * p_t) / xjac
                  p_y = (- x_t(ms,mt) * p_s + x_s(ms,mt) * p_t) / xjac

                  p_xx = (p_ss * y_t(ms,mt)**2 - 2.d0*p_st * y_s(ms,mt)*y_t(ms,mt) + p_tt * y_s(ms,mt)**2  &
                      + p_s * (y_st(ms,mt)*y_t(ms,mt) - y_tt(ms,mt)*y_s(ms,mt) )                          &
                      + p_t * (y_st(ms,mt)*y_s(ms,mt) - y_ss(ms,mt)*y_t(ms,mt) ) )  / xjac**2             &
                      - xjac_x * (p_s * y_t(ms,mt) - p_t * y_s(ms,mt)) / xjac**2

                  p_yy = (p_ss * x_t(ms,mt)**2 - 2.d0*p_st * x_s(ms,mt)*x_t(ms,mt) + p_tt * x_s(ms,mt)**2  &
                      + p_s * (x_st(ms,mt)*x_t(ms,mt) - x_tt(ms,mt)*x_s(ms,mt) )                          &
                      + p_t * (x_st(ms,mt)*x_s(ms,mt) - x_ss(ms,mt)*x_t(ms,mt) ) )     / xjac**2          &
                      - xjac_y * (- p_s * x_t(ms,mt) + p_t * x_s(ms,mt) ) / xjac**2

                  Bgrad_p = 0.d0
                  if (filter_parallel_n0 .gt. 0.d0) Bgrad_p = ( F0 / x_g(ms,mt) * p_p +  p_x * psi_y - p_y * psi_x ) / x_g(ms,mt)


                  if (apply_zonal) then

                    ELM(index_ij,index_kl)     = ELM(index_ij,index_kl)     + p * v        * xjac * x_g(ms,mt) * wst &

                                              + filter_n0       * (p_x * v_x + p_y * v_y) * xjac * x_g(ms,mt) * wst &

                                              + filter_hyper_n0 * (v_xx + v_x/x_g(ms,mt) + v_yy)*(p_xx + p_x/x_g(ms,mt) + p_yy) * xjac * x_g(ms,mt) * wst

                    ELM(index_ij,index_kl+1)   = ELM(index_ij,index_kl+1) &

                                              + filter_n0  * (p_x * v_x + p_y * v_y) * xjac * x_g(ms,mt) * wst


                    ELM(index_ij+1,index_kl)   = ELM(index_ij+1,index_kl)   + p * v   * xjac * x_g(ms,mt) * wst * zonal_factor

                    ELM(index_ij+1,index_kl+1) = ELM(index_ij+1,index_kl+1) &

                                              - filter_parallel_n0 * Bgrad_v_star * Bgrad_p / BB2 * xjac * x_g(ms,mt) * wst

                  else

                    ELM(index_ij,index_kl)     = ELM(index_ij,index_kl)     + p * v           * xjac * x_g(ms,mt) * wst &

                                              + filter_n0          * (p_x * v_x + p_y * v_y) * xjac * x_g(ms,mt) * wst &

                                              + filter_hyper_n0    * (v_xx + v_x/x_g(ms,mt) + v_yy)*(p_xx + p_x/x_g(ms,mt) + p_yy) * xjac * x_g(ms,mt) * wst &

                                              + filter_parallel_n0 * Bgrad_v_star * Bgrad_p / BB2 * xjac * x_g(ms,mt) * wst

                    ELM(index_ij+1,index_kl+1) = ELM(index_ij+1,index_kl+1)  + p * v      * xjac * x_g(ms,mt) * wst       ! (dummy equation)

                  endif

                enddo
              enddo
            enddo
          enddo
        enddo
      enddo

#ifdef PROJECTION_AXIS_BASIS
      ! Axis basis and integration functional were transformed before quadrature.

#endif
      ! Save contribution of this element in MUMPS format
      do i=1,n_vertex_max

        inode = element_list%element(i_elm)%vertex(i)

        do j=1,n_degrees

          index_rhs = 2*(node_list%node(inode)%index(j)-1) + 1   ! base index in the main matrix

#ifdef PROJECTION_AXIS_BASIS
          if(treat_axis)then
            ! Shared Cartesian axis indices receive contributions from many elements.
            !$omp atomic update
            integral_weights(index_rhs) = integral_weights(index_rhs) + basisfunction_volume(i,j)
          else
#endif
          integral_weights(index_rhs) = integral_weights(index_rhs) + basisfunction_volume(i,j)
#ifdef PROJECTION_AXIS_BASIS
          endif
#endif

          do im =1, 2

            index_ij = 2*n_degrees*(i-1) + 2 * (j-1) + im   ! index in the ELM matrix

            index_large_i = 2*(node_list%node(inode)%index(j)-1) + im   ! base index in the main matrix

            do k=1,n_vertex_max

              knode = element_list%element(i_elm)%vertex(k)

              do l=1,n_degrees

                do in =1, 2

                  index_kl = 2*n_degrees*(k-1) + 2 * (l-1) + in   ! index in the ELM matrix

                  index_large_k = 2*(node_list%node(knode)%index(l)-1) + in   ! base index in the main matrix

                ! Explicitly calculate the index

                  ilarge = in + 2*(l-1) + 2*(k-1)*n_degrees      &

                        + 2*(im-1)* n_vertex_max*n_degrees       &

                        + 4*(j-1) * n_vertex_max*n_degrees       &

                        + 4*(i-1) * n_vertex_max*n_degrees**2    &

                        + 4*(i_elm-1)*((n_vertex_max*n_degrees)**2 )

                  a_mat%irn(ilarge) = index_large_i
                  a_mat%jcn(ilarge) = index_large_k

                  if( fix_axis_nodes .and.  (node_list%node(inode)%axis_node .and. (j .eq. 3 .or. j .eq. 4)) .and. (index_large_i .eq. index_large_k) ) then
                      a_mat%val(ilarge) = 1.d12
                  else
                      a_mat%val(ilarge) = ELM(index_ij,index_kl) * TWOPI
                  endif

                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      do m=1,n_vertex_max
        call dealloc_node(nodes(m))
      enddo
    enddo
    !$omp end parallel do

    ! boundary conditions

    ilarge = nz_AA

    if (apply_dirichlet_condition) then

      do i=1,node_list%n_nodes

        if ((node_list%node(i)%boundary .eq. 2) .or. (node_list%node(i)%boundary .eq. 3) .or. &
            (node_list%node(i)%boundary .eq. 5) .or. (node_list%node(i)%boundary .eq. 9)) then

          do j=1,3,2         ! order
            do k=1,2         ! variables

              index1 = node_list%node(i)%index(j)

              ilarge = ilarge + 1

              a_mat%irn(ilarge) = 2*(index1-1) + k
              a_mat%jcn(ilarge) = 2*(index1-1) + k
              a_mat%val(ilarge) = 1.d12
            enddo
          enddo

        elseif ((node_list%node(i)%boundary .eq. 1) .or. (node_list%node(i)%boundary .eq. 3) .or. &
                (node_list%node(i)%boundary .eq. 4) .or. (node_list%node(i)%boundary .eq. 9)) then

          do j=1,2           ! order
            do k=1,2         ! variables

              index1 = node_list%node(i)%index(j)

              ilarge = ilarge + 1

              a_mat%irn(ilarge)     = 2*(index1-1) + k
              a_mat%jcn(ilarge)     = 2*(index1-1) + k
              a_mat%val(ilarge)     = 1.d12
            enddo
          enddo

        endif
      enddo

    endif

#ifdef PROJECTION_AXIS_BASIS
    ! The shared inactive equation needs one penalty per equation channel.
    if (first_axis_node > 0) then
      index1 = node_list%node(first_axis_node)%index(4)
      do k = 1, 2
        ilarge = ilarge + 1
        a_mat%irn(ilarge) = 2*(index1-1) + k
        a_mat%jcn(ilarge) = 2*(index1-1) + k
        a_mat%val(ilarge) = 1.d12
      enddo
    endif

#endif
    nz_AA = ilarge

    write(*,'(A,2e16.8)') 'area volume : ',area, volume

    a_mat%ng              = n_AA
    a_mat%nnz             = nz_AA
  end if

  call MPI_Bcast(a_mat%ng, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)
  call MPI_Bcast(a_mat%nnz, 1, MPI_INTEGER, 0, this_mpi_comm_world, ierr)

  end subroutine PROJECTION_ASSEMBLE_ZERO
