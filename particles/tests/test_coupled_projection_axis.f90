! Reproducible axis projection probe. Run in an empty output directory.
! Invoke coupled assembly explicitly in a tokamak build so the uncoupled
! reference uses the same physical (R,Z) coordinates and axis derivatives.
! Arguments: mesh.h5|patch direct|fft|uncoupled mass|perp|hyper|parallel|combined
!            axis|disabled [hyper coefficient] [poloidal coarsening stride] [bc|varying_psi]
! The last argument also accepts distinct_modes to check harmonic ordering,
! or unshared, vertices or constrained to test guards.
! The binary outputs retain triplets, geometry, raw/transformed loads and physical
! nodal solutions so comparisons need not rely on two implementations agreeing.
program test_coupled_projection_axis
use mpi_mod
use hdf5
use hdf5_io_module
use data_structure
use mod_parameters, only: n_tor, n_plane, n_degrees, n_vertex_max, n_coord_tor
use mod_model_settings, only: n_var
use phys_module, only: treat_axis, fix_axis_nodes, F0, central_mass, central_density, &
  use_mumps_prj, use_pastix_prj, use_strumpack_prj, use_mumps, use_pastix, use_strumpack, n_tor_fft_thresh
use basis_at_gaussian, only: initialise_basis, H,H_s,H_t,H_ss,H_tt,H_st,HZ,HZ_p
use gauss, only: n_gauss,wgauss
use tr_module, only: tr_meminit
use mod_project_particles, only: projection,new_projection
use mod_coupled_projection, only: coupled_assemble=>assemble_system,coupled_project=>project_only
use mod_uncoupled_projection, only: uncoupled_project=>project_only
use mod_axis_treatment, only: transform_projection_rhs_for_axis_element
use mod_particle_sim, only: particle_sim
use mod_sparse_data, only: mumps
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
integer, parameter :: nf=7
type(type_node_list) :: nl
type(type_element_list), allocatable, target :: el
type(projection) :: p
type(particle_sim) :: sim
integer(HID_T) :: fid
real*8, allocatable :: coords(:,:,:,:),values(:,:,:,:),sizes(:,:,:)
real*8, allocatable :: packed(:,:),raw(:,:,:,:,:)
integer, allocatable :: vertices(:,:)
real*8 :: r0,z0,length,perp,hyper,par,hyper_coefficient,x(2),xs(2),xt(2),jac,wt,dx,dy
real*8 :: f(nf),integral(nf),projected(nf),local_rhs(n_degrees,n_vertex_max,n_tor),value,vs,vt,gradient(2),exact_g(2)
real*8 :: errors(3,nf),s,t,phase
real*8 :: amplitudes(n_tor)
integer :: rank,np,ierr,nn,ne,npol,stride,i,j,e,k,ms,mt,iharm,c,index,unit,source_i,source_e,last_e
character(len=512) :: mesh,engine,filter_name,arg,filename
logical :: coupled,patch,dirichlet
call MPI_INIT(ierr)
call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
call MPI_COMM_SIZE(MPI_COMM_WORLD,np,ierr)
call tr_meminit(rank,np)
call init_threads()
call preset_parameters()
call det_modes()
call initialise_basis()
call get_command_argument(1,mesh)
call get_command_argument(2,engine)
call get_command_argument(3,filter_name)
call get_command_argument(4,arg)
treat_axis=trim(arg)/='disabled';fix_axis_nodes=.false.
coupled=trim(engine)/='uncoupled';patch=trim(mesh)=='patch'
if(trim(engine)/='direct'.and.trim(engine)/='fft'.and.trim(engine)/='uncoupled') &
  error stop 'Select direct, fft or uncoupled assembly'
if (n_degrees/=4.or.n_vertex_max/=4.or.n_coord_tor/=1) error stop 'Probe requires cubic, axisymmetric geometry'
#if STELLARATOR_MODEL
error stop 'This coupled/uncoupled comparison probe requires a tokamak build'
#endif
if (.not.coupled.and.mod(np,(n_tor+1)/2)/=0) error stop 'Use a multiple of the number of harmonic blocks MPI ranks'
F0=.655d0;central_mass=2;central_density=.8d0
use_mumps_prj=.true.;use_pastix_prj=.false.;use_strumpack_prj=.false.
use_mumps=.true.;use_pastix=.false.;use_strumpack=.false.
n_tor_fft_thresh=huge(1)
if(trim(engine)=='fft') n_tor_fft_thresh=0
hyper_coefficient=1.d-10
call get_command_argument(5,arg)
if(len_trim(arg)>0) read(arg,*) hyper_coefficient
stride=1
call get_command_argument(6,arg)
if(len_trim(arg)>0) read(arg,*) stride
call get_command_argument(7,arg)
dirichlet=trim(arg)=='bc'
amplitudes=1.d0
if(trim(arg)=='distinct_modes')then
 do iharm=2,n_tor
  amplitudes(iharm)=(-1.d0)**iharm*iharm
 enddo
endif
perp=0;hyper=0;par=0
select case(trim(filter_name))
case('mass')
case('perp');perp=1.d-4
case('hyper');hyper=hyper_coefficient
case('parallel');par=1.d-2
case('combined');perp=1.d-4;hyper=hyper_coefficient;par=1.d-2
case default;error stop 'Unknown filter'
end select
allocate(el)
if(patch)then
 nn=4;ne=1;r0=2;z0=0;length=1
 call init_node_list(nl,nn,0,n_var)
 el%n_elements=1;el%element(1)%vertex=[1,2,3,4];el%element(1)%size=1.d0
 do i=1,4
  s=0;if(i==2.or.i==3)s=1
  t=0;if(i>=3)t=1
  nl%node(i)%x=0
  nl%node(i)%x(1,1,:)=[2+s,s*t]
  nl%node(i)%x(1,2,:)=(1-2*s)*[1.d0,t]/3
  nl%node(i)%x(1,3,:)=(1-2*t)*[0.d0,s]/3
  nl%node(i)%x(1,4,:)=(1-2*s)*(1-2*t)*[0.d0,1.d0]/9
  nl%node(i)%axis_node=i==1.or.i==4
  nl%node(i)%index(1:4)=[1,2,3,4]
  if(.not.nl%node(i)%axis_node)nl%node(i)%index(1:4)=4*(i-1)+[1,2,3,4]
  nl%node(i)%values=0
 enddo
else
 if(stride<1.or.mod(255,stride)/=0)error stop 'Stride must divide 255'
 call HDF5_open(trim(mesh),fid,ierr)
 call HDF5_allocatable_array4D_reading(fid,coords,'x')
 call HDF5_allocatable_array4D_reading(fid,values,'values')
 call HDF5_allocatable_array3D_reading(fid,sizes,'size')
 call HDF5_allocatable_array2D_reading_int(fid,vertices,'vertex')
 call HDF5_close(fid)
 npol=255/stride;nn=2*npol;ne=npol
 r0=coords(1,1,1,1);z0=coords(1,1,1,2);length=.01d0
 call init_node_list(nl,nn,0,n_var)
 el%n_elements=ne
 do i=1,nn
  source_i=mod(i-1,npol)*stride+1
  if(i>npol)source_i=source_i+255
  nl%node(i)%x=coords(source_i,:,:,:)
  nl%node(i)%values=0
  nl%node(i)%values(1,:,1)=values(source_i,1,:,1)
  if(trim(arg)=='varying_psi'.and.n_tor>1)nl%node(i)%values(2,:,1)=.1d0*values(source_i,1,:,1)
  nl%node(i)%axis_node=i<=npol
  nl%node(i)%index(1:4)=[1,2,3,4]
  if(i>npol)nl%node(i)%index(1:4)=4*(i-npol)+[1,2,3,4]
 enddo
 do e=1,ne
  source_e=(e-1)*stride+1;last_e=source_e+stride-1;k=mod(e,npol)+1
  el%element(e)%vertex=[e,e+npol,k+npol,k]
  el%element(e)%size(1:2,:)=sizes(source_e,1:2,:)
  el%element(e)%size(3:4,:)=sizes(last_e,3:4,:)
  el%element(e)%size(:,3:4)=el%element(e)%size(:,3:4)*stride
  if(stride==1.and.any(el%element(e)%vertex/=vertices(e,:)))error stop 'Unexpected mesh ordering'
 enddo
endif
do e=1,ne
 el%element(e)%neighbours=0;el%element(e)%father=0;el%element(e)%n_sons=0
 el%element(e)%n_gen=0;el%element(e)%sons=0;el%element(e)%contain_node=0;el%element(e)%nref=0
enddo
 do i=1,nn
  nl%node(i)%deltas=0;nl%node(i)%boundary=0;nl%node(i)%boundary_index=0
  if(dirichlet.and..not.nl%node(i)%axis_node)nl%node(i)%boundary=1
  nl%node(i)%axis_dof=0
  if(nl%node(i)%axis_node)nl%node(i)%axis_dof=3
  nl%node(i)%constrained=.false.;nl%node(i)%parents=0;nl%node(i)%parent_elem=0
  nl%node(i)%ref_lambda=0;nl%node(i)%ref_mu=0
  if(.not.treat_axis)nl%node(i)%index(1:4)=4*(i-1)+[1,2,3,4]
 enddo
nl%n_dof=maxval(nl%node(1:nn)%index(4))*n_tor
select case(trim(arg))
case('unshared');nl%node(1)%index(2)=nl%n_dof+1
case('vertices')
 i=el%element(1)%vertex(1)
 el%element(1)%vertex(1)=el%element(1)%vertex(2)
 el%element(1)%vertex(2)=i
case('constrained');nl%node(1)%constrained=.true.
end select
sim%my_id=rank;sim%n_mpi=np;allocate(sim%groups(1));sim%time=0
if(coupled)then
 p%my_id=rank;p%n_mpi=np;p%mpi_comm_world=MPI_COMM_WORLD;p%my_id_n=rank;p%i_tor_local=1
 allocate(p%node_list,source=nl);call make_deep_copy_node_list(nl,p%node_list)
 allocate(p%element_list,source=el)
 p%solver%library=mumps;p%solver%projection=.true.;p%solver%verbose=.false.
 call coupled_assemble(nl,el,MPI_COMM_WORLD,p%a_mat,perp,hyper,par,dirichlet,p%system_size,p%n_dof)
else
 p=new_projection(nl,el,filter=perp,filter_n0=perp,filter_hyper=hyper,filter_hyper_n0=hyper, &
   filter_parallel=par,filter_parallel_n0=par,do_dirichlet=dirichlet,calc_integrals=.false.)
endif
if(p%my_id_n==0)then
 write(filename,'(A,I0,A)')'matrix_',p%i_tor_local,'.bin'
 open(newunit=unit,file=trim(filename),access='stream',form='unformatted',status='replace')
 write(unit)int(p%a_mat%ng),int(p%a_mat%nnz)
 write(unit)int(p%a_mat%irn(1:p%a_mat%nnz)),int(p%a_mat%jcn(1:p%a_mat%nnz)),p%a_mat%val(1:p%a_mat%nnz)
 if(.not.coupled.and.p%i_tor_local==1)write(unit)p%integral_weights
 close(unit)
endif
allocate(raw(4,4,ne,n_tor,nf),packed(nl%n_dof,nf));raw=0;packed=0;integral=0
! Independent analytic quadrature with the same physical geometry, without any
! production basis transform. Raw element loads exercise both projection RHS paths.
 do e=rank+1,ne,np
  do ms=1,n_gauss
   do mt=1,n_gauss
    call geometry(e,ms,mt,x,xs,xt,jac)
    call analytic(x,f)
    wt=2*acos(-1.d0)*wgauss(ms)*wgauss(mt)*jac*x(1)
    integral=integral+wt*f
    do iharm=1,n_tor
     phase=1.d0;if(iharm>1)phase=.5d0
     do i=1,4
      do j=1,4
       raw(j,i,e,iharm,:)=raw(j,i,e,iharm,:)+phase*wt*H(i,j,ms,mt)*el%element(e)%size(i,j)*f
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo
call MPI_ALLREDUCE(MPI_IN_PLACE,integral,nf,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
if(trim(arg)=='distinct_modes')then
 do iharm=2,n_tor
  raw(:,:,:,iharm,:)=amplitudes(iharm)*raw(:,:,:,iharm,:)
 enddo
endif
 do c=1,nf
  do e=1,ne
   local_rhs=raw(:,:,e,:,c)
   if(treat_axis)call transform_projection_rhs_for_axis_element(nl,el%element(e),e,local_rhs,n_tor)
   do i=1,4
    do j=1,4
     index=n_tor*(nl%node(el%element(e)%vertex(i))%index(j)-1)
     packed(index+1:index+n_tor,c)=packed(index+1:index+n_tor,c)+local_rhs(j,i,:)
    enddo
   enddo
  enddo
 enddo
call MPI_ALLREDUCE(MPI_IN_PLACE,packed,size(packed),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
allocate(p%rhs(4,4,ne,n_tor,6),p%rhs_f(4,4,ne,n_tor,1))
p%rhs=raw(:,:,:,:,1:6);p%rhs_f(:,:,:,:,1)=raw(:,:,:,:,7)
if(rank==0)then
 open(newunit=unit,file='fixture.bin',access='stream',form='unformatted',status='replace')
 write(unit)nn,ne,n_tor,n_plane,n_gauss,nl%n_dof,nf
 write(unit)r0,z0,length,perp,hyper,par
 write(unit)(nl%node(i)%x(1,:,:),i=1,nn)
 write(unit)(nl%node(i)%values(:,:,1),i=1,nn)
 write(unit)(nl%node(i)%index,i=1,nn)
 write(unit)(el%element(e)%vertex,e=1,ne)
 write(unit)(el%element(e)%size,e=1,ne)
 write(unit)H,H_s,H_t,H_ss,H_tt,H_st,wgauss,HZ,HZ_p,packed,integral
 close(unit)
endif
if(coupled)then
 call coupled_project(p,sim)
else
 call uncoupled_project(p,sim)
endif
if(rank==0)then
 do i=1,nn
  if(any(.not.ieee_is_finite(p%node_list%node(i)%values)))error stop 'Non-finite projection solution'
 enddo
 open(newunit=unit,file='solution.bin',access='stream',form='unformatted',status='replace')
 write(unit)(p%node_list%node(i)%values,i=1,nn)
 close(unit)
 errors=0;projected=0
 do e=1,ne
  do ms=1,n_gauss
   do mt=1,n_gauss
    call geometry(e,ms,mt,x,xs,xt,jac)
    call analytic(x,f)
    do c=1,nf
     dx=(x(1)-r0)/length;dy=(x(2)-z0)/length
     select case(c)
     case(1);exact_g=0
     case(2);exact_g=[1.d0,0.d0]/length
     case(3);exact_g=[0.d0,1.d0]/length
     case(4);exact_g=[2*dx,0.d0]/length
     case(5);exact_g=[dy,dx]/length
     case(6);exact_g=[0.d0,2*dy]/length
     case(7);exact_g=[2.d0,-3.d0]/length
     end select
     do iharm=1,n_tor
      value=0;vs=0;vt=0
      do i=1,4
       do j=1,4
        k=el%element(e)%vertex(i)
        wt=p%node_list%node(k)%values(iharm,j,c)*el%element(e)%size(i,j)
        value=value+wt*H(i,j,ms,mt);vs=vs+wt*H_s(i,j,ms,mt);vt=vt+wt*H_t(i,j,ms,mt)
       enddo
      enddo
      gradient=[xt(2)*vs-xs(2)*vt,-xt(1)*vs+xs(1)*vt]/jac
      errors(1,c)=max(errors(1,c),abs(value-amplitudes(iharm)*f(c)))
      errors(2,c)=max(errors(2,c),length*norm2(gradient-amplitudes(iharm)*exact_g) &
        /max(1.d0,abs(amplitudes(iharm))*length*norm2(exact_g)))
      if(iharm==1)projected(c)=projected(c)+value*2*acos(-1.d0)*x(1)*jac*wgauss(ms)*wgauss(mt)
     enddo
    enddo
   enddo
  enddo
 enddo
 errors(3,:)=abs(projected-integral)
 do c=1,nf
  write(*,'(A,I2,3ES24.15)')'VALUE_GRADIENT_CONSERVATION ',c,errors(:,c)
 enddo
 if(patch.and.trim(filter_name)=='mass'.and.treat_axis)then
  if(maxval(errors)>1.d-10)error stop 'Polynomial patch projection failed'
 endif
endif
call MPI_FINALIZE(ierr)
contains
subroutine geometry(ie,gs,gt,xx,ss,tt,jacobian)
integer,intent(in)::ie,gs,gt
real*8,intent(out)::xx(2),ss(2),tt(2),jacobian
integer::iv,jd,ivg
xx=0;ss=0;tt=0
 do iv=1,4
  ivg=el%element(ie)%vertex(iv)
  do jd=1,4
   xx=xx+nl%node(ivg)%x(1,jd,:)*el%element(ie)%size(iv,jd)*H(iv,jd,gs,gt)
   ss=ss+nl%node(ivg)%x(1,jd,:)*el%element(ie)%size(iv,jd)*H_s(iv,jd,gs,gt)
   tt=tt+nl%node(ivg)%x(1,jd,:)*el%element(ie)%size(iv,jd)*H_t(iv,jd,gs,gt)
  enddo
 enddo
jacobian=ss(1)*tt(2)-ss(2)*tt(1)
end subroutine
subroutine analytic(xx,ff)
real*8,intent(in)::xx(2)
real*8,intent(out)::ff(nf)
real*8::xr,zr
xr=(xx(1)-r0)/length;zr=(xx(2)-z0)/length
ff=[1.d0,xr,zr,xr*xr,xr*zr,zr*zr,1+2*xr-3*zr]
end subroutine
end program test_coupled_projection_axis
