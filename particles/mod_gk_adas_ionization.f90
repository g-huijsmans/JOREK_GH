!> Stage 1: piecewise-constant OpenADAS selection around the existing transaction.
!> No electron cooling/radiation: binding energy is an UNAPPLIED obligation.
module mod_gk_adas_ionization
use mpi
use, intrinsic :: iso_fortran_env, only: int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use constants, only: ATOMIC_MASS_UNIT, EL_CHG, K_BOLTZ
use data_structure, only: type_node_list
use mod_openadas, only: ADF11, read_adf11
use mod_particle_sim, only: particle_sim
use mod_particle_types, only: particle_kinetic_leapfrog, particle_gc_vpar
use mod_particle_slot_pool, only: particle_slot_registry, peek_particle_slots
use mod_gk_neutral_ionization
use mod_gk_gc_boundary
use mod_gk_neutrals, only: push_gk_neutral_ballistic
use mod_gk_neutral_trajectory, only: validate_neutral_start_coordinates, verify_neutral_trajectory, side_correction, &
  INTERIOR_ENDPOINT, WALL_CROSSING, UNRESOLVED, boundary_sides
use mod_boundary, only: wall_normal_vector
use mod_pcg32_rng, only: pcg32_rng
use mod_random_seed, only: random_seed
use mod_interp, only: interp_0
use mod_export_restart, only: export_restart
implicit none
private
public :: gk_adas_ionization_state, initialize_gk_adas_ionization, cache_ionization_profiles
public :: advance_gk_adas_ionization, report_gk_adas_ionization
public :: thermal_electron_moments, scd_frequency, ionization_probability, validate_scd
public :: sample_ionization_time, stage_ionization_motion
real*8, parameter :: density_floor=1.d14, temperature_floor_eV=1.d0
type :: gk_adas_ionization_state
  logical :: enabled=.false., have_profiles=.false., diagnostics=.false.
  type(gk_neutral_ionization_state) :: conversion
  logical :: keep_neutral=.false., rejection_diagnostics=.false.
  type(gc_boundary_geometry) :: boundary
  ! Committed global attempt counts/weights: Poisson, wall first, converted, outside, fatal.
  integer(int64) :: boundary_counts(5)=0
  real*8 :: boundary_weights(5)=0.d0
  integer :: boundary_unit=0,rejection_unit=0
  type(pcg32_rng) :: rng
  type(type_node_list) :: profiles
  real*8 :: profile_time=0.d0, binding_eV=13.6d0, elapsed=0.d0
  integer :: step_unit=0, event_unit=0, sample_unit=0
end type
! Event-only storage: geometrically grown, never sized to the allocated population.
type :: ionization_event
  integer :: marker=0
  real*8 :: time=0.d0, tau=0.d0, uniform=0.d0, record(14)=0.d0
  type(particle_kinetic_leapfrog) :: source
  type(gk_ionization_preflight) :: prepared
  type(gc_boundary_evidence) :: evidence
end type
contains

subroutine global_check(error,message)
  integer, intent(in) :: error
  character(len=*), intent(in) :: message
  integer :: global_error,ierr
  call MPI_ALLREDUCE(error,global_error,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
  if(global_error/=0) then
    if(error/=0) write(*,*) 'ERROR: GK ADAS ionization: ',trim(message),' status=',error
    call MPI_ABORT(MPI_COMM_WORLD,global_error,ierr)
  endif
end subroutine

integer function validate_scd(table) result(error)
  type(ADF11), intent(in) :: table
  integer :: nd,nt
  error=1
  if(.not.allocated(table%density).or..not.allocated(table%temperature)) return
  if(.not.allocated(table%GRC).or..not.allocated(table%GRCFspline)) return
  if(table%n_Z/=1.or.table%izmin/=1.or.table%izmax/=1) return
  nd=size(table%density); nt=size(table%temperature)
  if(nd<2.or.nt<2.or.lbound(table%GRC,3)/=0) return
  if(size(table%GRC,1)/=nd.or.size(table%GRC,2)/=nt) return
  if(.not.all(ieee_is_finite(table%density)).or..not.all(ieee_is_finite(table%temperature))) return
  if(.not.all(ieee_is_finite(table%GRC(:,:,0)))) return
  if(any(table%density(2:)<=table%density(:nd-1))) return
  if(any(table%temperature(2:)<=table%temperature(:nt-1))) return
  error=0
end function

! P is the uncentered SI pressure using the CONFIGURED mass, not a different m_e.
! Finite density and temperature are floored at the legacy ionization thresholds.
! floor_flags: bit 0 = density, bit 1 = temperature. Nonfinite input remains invalid.
subroutine thermal_electron_moments(ne,pressure,momentum,mass_kg,te_eV,u,status,ne_used,floor_flags)
  real*8, intent(in) :: ne,pressure,momentum,mass_kg
  real*8, intent(out) :: te_eV,u
  integer, intent(out) :: status
  real*8, optional, intent(out) :: ne_used
  integer, optional, intent(out) :: floor_flags
  real*8 :: bulk,thermal,density
  integer :: flags
  te_eV=temperature_floor_eV;u=0.d0;status=2;flags=0
  if(present(ne_used)) ne_used=density_floor
  if(present(floor_flags)) floor_flags=0
  if(.not.all(ieee_is_finite([ne,pressure,momentum,mass_kg])).or.mass_kg<=0.d0) return
  density=max(ne,density_floor)
  if(ne<density_floor) flags=ibset(flags,0)
  if(present(ne_used)) ne_used=density
  u=momentum/density
  bulk=mass_kg*density*u*u/3.d0;thermal=pressure-bulk
  if(.not.all(ieee_is_finite([u,bulk,thermal]))) return
  te_eV=thermal/(EL_CHG*density)
  if(.not.ieee_is_finite(te_eV)) return
  if(te_eV<temperature_floor_eV) flags=ibset(flags,1)
  te_eV=max(te_eV,temperature_floor_eV)
  if(present(floor_flags)) floor_flags=flags
  status=0
end subroutine

! SCD uses log10(m^-3), log10(K), and returns m^3/s; hydrogen source charge = 0.
! Adopt the legacy kinetic model's <=1 eV / <=1e14 m^-3 exclusion, also respecting
! the actual table lower limits. Upper out-of-range values cause a controlled failure.
subroutine scd_frequency(table,ne,te_eV,nu,status)
  type(ADF11), intent(in) :: table
  real*8, intent(in) :: ne,te_eV
  real*8, intent(out) :: nu
  integer, intent(out) :: status
  real*8 :: ln,lt,coefficient
  nu=0.d0; status=2
  if(.not.all(ieee_is_finite([ne,te_eV]))) return
  if(ne<0.d0.or.te_eV<0.d0) return
  status=1
  if(ne<=density_floor.or.te_eV<=temperature_floor_eV) return
  ln=log10(ne);lt=log10(te_eV*EL_CHG/K_BOLTZ)
  if(ln<table%density(1).or.lt<table%temperature(1)) return
  status=4
  if(ln>maxval(table%density).or.lt>maxval(table%temperature)) return
  call table%interp(0,ln,lt,coefficient)
  status=5
  if(.not.ieee_is_finite(coefficient).or.coefficient<0.d0) return
  nu=ne*coefficient
  if(.not.ieee_is_finite(nu)) return
  status=0
end subroutine

pure real*8 function ionization_probability(nu,dt) result(p)
  real*8, intent(in) :: nu,dt
  real*8 :: x
  p=-1.d0
  if(.not.all(ieee_is_finite([nu,dt]))) return
  if(nu<0.d0.or.dt<0.d0) return
  p=0.d0
  if(nu==0.d0.or.dt==0.d0) return
  ! Avoid overflow and cancellation at both ends of the probability interval.
  if(nu>=700.d0/dt) then
    p=1.d0
  else
    x=nu*dt
    if(x<1.d-5) then
      p=x*(1.d0-x*(0.5d0-x*(1.d0/6.d0-x/24.d0)))
    else
      p=1.d0-exp(-x)
    endif
  endif
end function

! One uniform is shared with Stage 1. Its Bernoulli decision remains authoritative
! at rounded endpoints; waiting-time localization adds no RNG calls.
pure subroutine sample_ionization_time(nu,dt,uniform,tau,event,status)
  real*8, intent(in) :: nu,dt,uniform
  real*8, intent(out) :: tau
  logical, intent(out) :: event
  integer, intent(out) :: status
  real*8 :: optical_depth,p
  event=.false.;tau=huge(1.d0);status=1
  if(.not.all(ieee_is_finite([nu,dt,uniform]))) return
  if(nu<0.d0.or.dt<=0.d0.or.uniform<0.d0.or.uniform>=1.d0) return
  status=0
  p=ionization_probability(nu,dt)
  if(uniform>=p) return
  event=.true.
  if(uniform<1.d-4) then
    optical_depth=uniform*(1.d0+uniform*(0.5d0+uniform*(1.d0/3.d0+ &
      uniform*(0.25d0+uniform*0.2d0))))
  else
    optical_depth=-log(1.d0-uniform)
  endif
  tau=optical_depth/nu
  if(tau>=dt) then
    ! A rounded Bernoulli threshold can differ by an ulp from inverse-log timing.
    if(tau-dt>32.d0*epsilon(dt)*max(tau,dt)) then
      status=2;return
    endif
    tau=nearest(dt,-1.d0)
  endif
end subroutine

! Pure staging of ballistic motion and FIRST wall contact, including crossings
! with a geometrically interior endpoint. Only selected candidates use this path.
subroutine stage_ionization_motion(sim,original,tau,substep,source,hit,wall_elapsed)
  class(particle_sim), intent(in) :: sim
  type(particle_kinetic_leapfrog), intent(in) :: original
  real*8, intent(in) :: tau,substep
  type(particle_kinetic_leapfrog), intent(out) :: source
  type(side_correction), intent(out) :: hit
  real*8, intent(out) :: wall_elapsed
  type(particle_kinetic_leapfrog) :: start
  real*8 :: remaining,h,elapsed,distances(4),normal(3)
  logical :: sides(4),valid_start
  source=original;wall_elapsed=0.d0
  hit=side_correction();hit%reason='invalid reaction flight interval'
  if(.not.all(ieee_is_finite([tau,substep])).or.tau<0.d0.or.substep<=0.d0) return
  if(original%i_elm<1.or.original%i_elm>sim%fields%element_list%n_elements) return
  if(.not.all(ieee_is_finite([original%x,original%v,original%st]))) return
  if(tau==0.d0) then
    ! Exact zero has nonzero probability for a finite-bit RNG. No artificial motion.
    call validate_neutral_start_coordinates(sim%fields%node_list,sim%fields%element_list, &
      original%i_elm,original%x,original%st,source%st,valid_start)
    if(.not.valid_start) return
    hit%status=INTERIOR_ENDPOINT;hit%element=original%i_elm;hit%st=source%st
    sides=boundary_sides(sim%fields%node_list,sim%fields%element_list,original%i_elm)
    distances=[source%st(2),1.d0-source%st(1),1.d0-source%st(2),source%st(1)]
    if(any(sides.and.distances==0.d0)) then
      normal=wall_normal_vector(sim%fields%node_list,sim%fields%element_list,original%i_elm, &
        source%st(1),source%st(2))
      if(dot_product(original%v,normal)<0.d0) hit%status=WALL_CROSSING
    endif
    return
  endif
  remaining=tau;elapsed=0.d0
  do while(remaining>0.d0)
    h=min(remaining,substep);start=source
    call push_gk_neutral_ballistic(source,h)
    call verify_neutral_trajectory(sim%fields%node_list,sim%fields%element_list,start%i_elm, &
      start%st,start%x,start%v,h,hit,source%x,source%v)
    if(hit%status==WALL_CROSSING) then
      wall_elapsed=elapsed+hit%lambda*h
      return ! The live neutral stays untouched; normal wall processing owns it.
    endif
    if(hit%status/=INTERIOR_ENDPOINT) return
    source%i_elm=hit%element;source%st=hit%st
    elapsed=elapsed+h
    remaining=remaining-h
  enddo
end subroutine

subroutine append_ionization_event(events,n,event)
  type(ionization_event), allocatable, intent(inout) :: events(:)
  integer, intent(inout) :: n
  type(ionization_event), intent(in) :: event
  type(ionization_event), allocatable :: grown(:)
  if(n==size(events)) then
    allocate(grown(max(16,2*n)))
    grown(:n)=events(:n);call move_alloc(grown,events)
  endif
  n=n+1;events(n)=event
end subroutine

subroutine append_wall_first(indices,n,j)
  integer, allocatable, intent(inout) :: indices(:)
  integer, intent(inout) :: n
  integer, intent(in) :: j
  integer, allocatable :: grown(:)
  if(n==size(indices)) then
    allocate(grown(max(16,2*n)))
    grown(:n)=indices(:n);call move_alloc(grown,indices)
  endif
  n=n+1;indices(n)=j
end subroutine

subroutine initialize_gk_adas_ionization(sim,state,enabled,ion,electron,neutral,suffix,directory,diagnostics, &
  outside_gc_action,rejection_diagnostics)
  class(particle_sim), intent(inout) :: sim
  type(gk_adas_ionization_state), intent(out) :: state
  logical, intent(in) :: enabled,diagnostics
  integer, intent(in) :: ion,electron,neutral
  character(len=*), intent(in) :: suffix,directory
  character(len=*), optional,intent(in) :: outside_gc_action
  logical,optional,intent(in) :: rejection_diagnostics
  integer :: error,seed
  logical :: exists
  character(len=160) :: path
  character(len=64) :: filename
  state%enabled=enabled;state%diagnostics=diagnostics
  error=0
  if(present(outside_gc_action))then
    select case(trim(outside_gc_action))
    case('abort')
    case('keep_neutral')
      state%keep_neutral=.true.
    case default
      error=1
    end select
  endif
  call global_check(error,'outside_gc_action must be abort or keep_neutral')
  if(present(rejection_diagnostics))state%rejection_diagnostics=rejection_diagnostics
  if(.not.enabled) return ! No table access, random seed or random draws when disabled.
  call initialize_gk_neutral_ionization(sim,ion,electron,neutral,state%conversion)
  call build_gc_boundary_geometry(sim%fields%node_list,sim%fields%element_list,state%boundary)
  error=0
  if(len_trim(suffix)==0.or.len_trim(suffix)>8.or.len_trim(directory)+len_trim(suffix)+7>120) error=1
  path=trim(directory)//'scd'//trim(suffix)//'.dat';inquire(file=trim(path),exist=exists)
  if(.not.exists) error=1
  path=trim(directory)//'acd'//trim(suffix)//'.dat';inquire(file=trim(path),exist=exists)
  if(.not.exists) error=1 ! read_adf11 requires ACD even though this stage only uses SCD.
  call global_check(error,'missing/invalid ACD/SCD path (directory needs a trailing slash)')
  ! Dedicated-main loading: coupling_scheme remains non; legacy ncs/ics are untouched.
  sim%groups(neutral)%ad=read_adf11(sim%my_id,trim(suffix),trim(directory))
  error=validate_scd(sim%groups(neutral)%ad%SCD)
  call global_check(error,'invalid hydrogen SCD table')
  if(allocated(sim%groups(neutral)%ad%ionisation_energy)) then
    state%binding_eV=sim%groups(neutral)%ad%ionisation_energy(1)
  endif
  error=0
  if(.not.ieee_is_finite(state%binding_eV)) error=1
  if(abs(state%binding_eV-13.6d0)>0.1d0) error=1
  call global_check(error,'invalid hydrogen binding energy')
  seed=random_seed();error=0
  if(seed==0) error=1
  call global_check(error,'zero ionization seed')
  ! Disjoint from positive recycling rank+1 and negative reflection streams.
  call state%rng%initialize(1,seed,sim%n_mpi,100000000+sim%my_id)
  write(filename,'(A,I5.5,A)')'gk_ion_events_rank',sim%my_id,'.dat'
  open(newunit=state%event_unit,file=trim(filename),status='replace')
  write(state%event_unit,'(A)') '# step marker time profile_time weight R Z phi vxR vxZ vxphi ne Te_eV upar nu P U tau event_time reaction_R reaction_Z reaction_phi reaction_vR reaction_vZ reaction_vphi reaction_element reaction_s reaction_t ion_element ion_R ion_Z ion_phi ion_s ion_t'
  if(diagnostics) then
    write(filename,'(A,I5.5,A)')'gk_ion_samples_rank',sim%my_id,'.dat'
    open(newunit=state%sample_unit,file=trim(filename),status='replace')
    write(state%sample_unit,'(A)') '# ATTEMPT samples; step commits only when in step ledger: step marker time profile_time weight R Z phi vxR vxZ vxphi ne Te_eV upar nu P U tau'
  endif
  if(state%rejection_diagnostics)then
    write(filename,'(A,I5.5,A)')'gk_ion_veto_rank',sim%my_id,'.dat'
    open(newunit=state%rejection_unit,file=trim(filename),status='replace')
    write(state%rejection_unit,'(A)') '# COMMITTED outside-GC attempts; repeated neutral attempts are not distinct particles'
    call boundary_record_header(state%rejection_unit)
  endif
  if(sim%my_id==0) then
    open(newunit=state%boundary_unit,file='gk_ionization_boundary_steps.dat',status='replace')
    write(state%boundary_unit,'(A)') '# step Poisson wall_first converted outside fatal W_Poisson W_wall_first W_converted W_outside W_fatal outside_fraction_after_wall outside_fraction_all weighted_fraction_after_wall weighted_fraction_all preflight_seconds'
    write(*,*) 'GK ionization outside GC keep_neutral / closed-wall certificate=',state%keep_neutral,state%boundary%valid
    open(newunit=state%step_unit,file='gk_ionization_steps.dat',status='replace')
    write(state%step_unit,'(A)') '# step rate_time outer_end_time profile_time age active selected guard density_floored temperature_floored poisson_selected wall_first expected_W actual_W active_W active_kinetic_J min_nu max_nu seconds min_free_ion min_free_electron rate_seconds rng_wait_seconds flight_seconds conversion_seconds mpi_seconds'
    write(*,*) 'GK ADAS SCD source z=0; log10(m^-3), log10(K), coefficient m^3/s; suffix=',suffix
    write(*,*) 'GK ADAS log density/temperature bounds=',sim%groups(neutral)%ad%SCD%density([1,size(sim%groups(neutral)%ad%SCD%density)]), &
      sim%groups(neutral)%ad%SCD%temperature([1,size(sim%groups(neutral)%ad%SCD%temperature)])
    write(*,*) 'GK ADAS finite moment floors: ne [m^-3], Te [eV]=',density_floor,temperature_floor_eV
    write(*,*) 'GK ADAS configured electron mass kg=',sim%groups(electron)%mass*ATOMIC_MASS_UNIT
    write(*,*) 'GK ADAS binding eV (UNAPPLIED electron-energy loss)=',state%binding_eV
  endif
end subroutine

subroutine local_rate(sim,state,nodes,j,ne,te,u,nu,status,floor_flags)
  class(particle_sim), intent(in) :: sim
  type(gk_adas_ionization_state), intent(in) :: state
  type(type_node_list), intent(in) :: nodes
  integer, intent(in) :: j
  real*8, intent(out) :: ne,te,u,nu
  integer, intent(out) :: status
  integer, optional, intent(out) :: floor_flags
  real*8 :: moments(3)
  integer :: g,e
  g=state%conversion%neutral_group;e=state%conversion%electron_group
  associate(p=>sim%groups(g)%particles(j))
  call interp_0(nodes,sim%fields%element_list,p%i_elm,[2,4,6],3,p%st(1),p%st(2),p%x(3),moments)
  end associate
  ne=moments(1);nu=0.d0
  call thermal_electron_moments(moments(1),moments(2),moments(3), &
    sim%groups(e)%mass*ATOMIC_MASS_UNIT,te,u,status,ne,floor_flags)
  if(status/=0) return
  call scd_frequency(sim%groups(g)%ad%SCD,ne,te,nu,status)
end subroutine

subroutine cache_ionization_profiles(sim,state,nodes,time,projection_seconds)
  class(particle_sim), intent(in) :: sim
  type(gk_adas_ionization_state), intent(inout) :: state
  type(type_node_list), intent(in) :: nodes
  real*8, intent(in) :: time,projection_seconds
  real*8 :: ne,te,u,old_nu,new_nu,local(4),total(4)
  integer :: j,g,status,ierr
  if(.not.state%enabled) return
  local=0.d0;g=state%conversion%neutral_group
  if(state%have_profiles) then
    do j=1,size(sim%groups(g)%particles)
      if(sim%groups(g)%particles(j)%i_elm<=0) cycle
      call local_rate(sim,state,state%profiles,j,ne,te,u,old_nu,status)
      if(status>1) then
        local(4)=local(4)+1.d0
        cycle
      endif
      call local_rate(sim,state,nodes,j,ne,te,u,new_nu,status)
      if(status>1) then
        local(4)=local(4)+1.d0
        cycle
      endif
      local(1)=local(1)+sim%groups(g)%particles(j)%weight*abs(new_nu-old_nu)
      local(2)=local(2)+sim%groups(g)%particles(j)%weight*new_nu
      local(3)=local(3)+1.d0
    enddo
  endif
  call MPI_ALLREDUCE(local,total,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
  state%profiles=nodes ! Allocatable components deep-copy; never alias collision profiles.
  state%profile_time=time;state%have_profiles=.true.
  if(sim%my_id==0) write(*,'(A,6ES24.15)') 'GK ionization profile time/seconds/drift_abs/new_rate/valid_markers/invalid_markers=', &
    time,projection_seconds,total
end subroutine

subroutine advance_gk_adas_ionization(sim,state,registry,step,start_time,dt,reaction_time,wall_first_indices,substep_dt,ierr)
  class(particle_sim), intent(inout) :: sim
  type(gk_adas_ionization_state), intent(inout) :: state
  type(particle_slot_registry), intent(inout) :: registry
  integer, intent(in) :: step
  real*8, intent(in) :: start_time,dt,reaction_time
  integer, allocatable, intent(out) :: wall_first_indices(:)
  real*8, optional, intent(in) :: substep_dt
  integer, optional, intent(out) :: ierr
  type(pcg32_rng) :: staged_rng
  type(gk_neutral_ionization_state) :: staged_conversion
  type(ionization_event), allocatable :: events(:),vetoes(:),failures(:)
  type(ionization_event) :: candidate
  type(side_correction) :: hit
  integer, allocatable :: wall_candidates(:),ion_slots(:)
  real*8 :: ne,te,u,nu,p,ran(1),t0,local(9),total(9),lo,hi,glo,ghi,seconds,moments(3)
  real*8 :: tau,wall_elapsed,substep,tmark,times(6),global_times(6),vote_seconds,fractions(4)
  integer :: g,j,k,n,nwall,nveto,nfail,classification,status,error,mpierr,counts(9),global_counts(9),capacity(2),min_capacity(2),floor_flags,peek_error
  logical :: selected
  character(len=80) :: failure_file
  integer :: failure_unit
  allocate(wall_first_indices(0))
  if(present(ierr)) ierr=0
  if(.not.state%enabled) return
  t0=MPI_WTIME();error=0;times=0.d0
  substep=dt;if(present(substep_dt)) substep=substep_dt
  if(.not.state%have_profiles) error=1
  if(.not.all(ieee_is_finite([start_time,dt,reaction_time,substep]))) error=1
  if(min(dt,substep)<=0.d0.or.start_time<state%profile_time) error=1
  if(abs(reaction_time-start_time-dt)>32.d0*epsilon(dt)*max(abs(start_time),abs(reaction_time),dt)) error=1
  tmark=MPI_WTIME()
  call MPI_ALLREDUCE(error,status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpierr)
  times(5)=times(5)+MPI_WTIME()-tmark
  if(status/=0) then
    if(sim%my_id==0) write(*,*) 'ERROR: GK ionization invalid interval or missing/future profile'
    if(present(ierr)) then
      ierr=status;return
    endif
    call MPI_ABORT(MPI_COMM_WORLD,status,mpierr)
  endif
  g=state%conversion%neutral_group
  allocate(events(0),vetoes(0),failures(0),wall_candidates(0))
  staged_rng=state%rng;n=0;nwall=0;nveto=0;nfail=0;counts=0;local=0.d0;lo=huge(1.d0);hi=0.d0
  select type(q=>sim%groups(g)%particles)
  type is(particle_kinetic_leapfrog)
    do j=1,size(q)
      if(q(j)%i_elm<=0) cycle
      if(state%diagnostics) tmark=MPI_WTIME()
      call local_rate(sim,state,state%profiles,j,ne,te,u,nu,status,floor_flags)
      if(state%diagnostics) times(1)=times(1)+MPI_WTIME()-tmark
      if(state%diagnostics) tmark=MPI_WTIME()
      call staged_rng%next(ran) ! One draw per active neutral, including zero rate.
      counts(1)=counts(1)+1
      if(status>1) then
        write(*,'(A,4I12,12ES24.15)')'GK ionization invalid local rate rank/marker/element/status/x/st/ne/Te/u=', &
          sim%my_id,j,q(j)%i_elm,status,q(j)%x,q(j)%st,ne,te,u
        call interp_0(state%profiles,sim%fields%element_list,q(j)%i_elm,[2,4,6],3, &
          q(j)%st(1),q(j)%st(2),q(j)%x(3),moments)
        write(*,'(A,3ES25.16E3)') 'GK invalid raw moments ne/pressure/parallel_moment=',moments
        error=status;counts(9)=counts(9)+1;local(9)=local(9)+q(j)%weight
        cycle
      endif
      if(status==1) counts(3)=counts(3)+1
      if(btest(floor_flags,0)) counts(4)=counts(4)+1
      if(btest(floor_flags,1)) counts(5)=counts(5)+1
      p=ionization_probability(nu,dt)
      selected=ran(1)<p;tau=huge(1.d0);status=0
      if(selected) call sample_ionization_time(nu,dt,ran(1),tau,selected,status)
      if(state%diagnostics) times(2)=times(2)+MPI_WTIME()-tmark
      if(status/=0) then
        error=6;counts(9)=counts(9)+1;local(9)=local(9)+q(j)%weight;cycle
      endif
      candidate%marker=j;candidate%uniform=ran(1);candidate%tau=tau
      candidate%record=[start_time,state%profile_time,q(j)%weight,q(j)%x,q(j)%v,ne,te,u,nu,p]
      ! Attempt records are audit evidence, not committed events. The step file is
      ! the commit ledger; a failed step never contributes to physical diagnostics.
      if(state%diagnostics) write(state%sample_unit,'(2I12,16ES25.16E3)')step,j,candidate%record,ran(1),tau
      local(1)=local(1)+q(j)%weight*p;lo=min(lo,nu);hi=max(hi,nu)
      local(3)=local(3)+q(j)%weight
      local(4)=local(4)+q(j)%weight*sim%groups(g)%mass*ATOMIC_MASS_UNIT*sum(q(j)%v**2)/2.d0
      if(.not.selected) cycle
      counts(6)=counts(6)+1;local(5)=local(5)+q(j)%weight
      candidate%time=start_time+tau
      tmark=MPI_WTIME()
      call stage_ionization_motion(sim,q(j),tau,substep,candidate%source,hit,wall_elapsed)
      times(3)=times(3)+MPI_WTIME()-tmark
      select case(hit%status)
      case(INTERIOR_ENDPOINT)
        tmark=MPI_WTIME()
        call preflight_gk_ionization(sim,state%conversion,candidate%source,candidate%time,state%boundary, &
          candidate%prepared,classification,candidate%evidence,original=q(j))
        times(6)=times(6)+MPI_WTIME()-tmark
        select case(classification)
        case(GC_VALID)
          call append_ionization_event(events,n,candidate)
          local(2)=local(2)+q(j)%weight;local(7)=local(7)+q(j)%weight
        case(GC_OUTSIDE_PHYSICAL_DOMAIN)
          counts(8)=counts(8)+1;local(8)=local(8)+q(j)%weight
          if(state%keep_neutral)then
            if(state%rejection_diagnostics)call append_ionization_event(vetoes,nveto,candidate)
            ! The source has not moved. Verify its FULL normal passive interval.
            call append_wall_first(wall_candidates,nwall,j)
          else
            error=8
            call append_ionization_event(failures,nfail,candidate)
          endif
        case default
          error=9;counts(9)=counts(9)+1;local(9)=local(9)+q(j)%weight
          call append_ionization_event(failures,nfail,candidate)
        end select
      case(WALL_CROSSING)
        ! Preserve the existing wall/reflection operator and its unused-time rule.
        ! Force first-contact verification there even if its endpoint is inside.
        call append_wall_first(wall_candidates,nwall,j)
        counts(7)=counts(7)+1;local(6)=local(6)+q(j)%weight
      case default
        error=7;counts(9)=counts(9)+1;local(9)=local(9)+q(j)%weight
        write(*,'(A,3I12,3ES25.16E3)') 'GK ionization unresolved flight rank/step/marker/tau/outer_dt/substep=', &
          sim%my_id,step,j,tau,dt,substep
        write(*,*) 'trajectory reason=',trim(hit%reason),' source x/v/st/element=',q(j)%x,q(j)%v,q(j)%st,q(j)%i_elm
      end select
    enddo
  end select
  tmark=MPI_WTIME()
  call MPI_ALLREDUCE(error,status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpierr)
  times(5)=times(5)+MPI_WTIME()-tmark
  if(status/=0) then
    call capture_preflight_failure(sim,state,registry,failures(:nfail),step,status,start_time,dt,substep,1,counts,local)
    if(present(ierr)) then
      ierr=status;return
    endif
    call MPI_ABORT(MPI_COMM_WORLD,status,mpierr)
  endif
  allocate(ion_slots(n))
  call peek_particle_slots(registry%pool(state%conversion%ion_group),n,ion_slots,peek_error)
  staged_conversion=state%conversion
  tmark=MPI_WTIME()
  call ionize_selected_gk_neutrals(sim,staged_conversion,registry,events(:n)%marker,reaction_time,status, &
    reaction_times=events(:n)%time,reaction_sources=events(:n)%source,vote_seconds=vote_seconds,prepared_products=events(:n)%prepared)
  times(4)=MPI_WTIME()-tmark-vote_seconds;times(5)=times(5)+vote_seconds
  if(status/=0) then
    call capture_preflight_failure(sim,state,registry,events(:n),step,status,start_time,dt,substep,2,counts,local)
    if(present(ierr)) then
      ierr=status;return
    endif
    call MPI_ABORT(MPI_COMM_WORLD,status,mpierr)
  endif
  state%rng=staged_rng;state%conversion=staged_conversion
  wall_first_indices=wall_candidates(:nwall)
  do k=1,nveto
    call write_boundary_record(state%rejection_unit,sim,step,vetoes(k),g)
  enddo
  if(state%rejection_diagnostics)flush(state%rejection_unit)
  select type(ions=>sim%groups(state%conversion%ion_group)%particles)
  type is(particle_gc_vpar)
    do k=1,n
      write(state%event_unit,'(2I12,23ES25.16E3,I12,2ES25.16E3,I12,5ES25.16E3)') &
        step,events(k)%marker,events(k)%record,events(k)%uniform,events(k)%tau,events(k)%time, &
        events(k)%source%x,events(k)%source%v,events(k)%source%i_elm,events(k)%source%st, &
        ions(ion_slots(k))%i_elm,ions(ion_slots(k))%x,ions(ion_slots(k))%st
    enddo
  end select
  flush(state%event_unit)
  if(state%diagnostics) flush(state%sample_unit)
  counts(2)=n
  tmark=MPI_WTIME()
  call MPI_ALLREDUCE(counts,global_counts,9,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,mpierr)
  call MPI_ALLREDUCE(local,total,9,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mpierr)
  call MPI_ALLREDUCE(lo,glo,1,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,mpierr)
  call MPI_ALLREDUCE(hi,ghi,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,mpierr)
  capacity=[registry%pool(state%conversion%ion_group)%n_free,registry%pool(state%conversion%electron_group)%n_free]
  call MPI_ALLREDUCE(capacity,min_capacity,2,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpierr)
  times(5)=times(5)+MPI_WTIME()-tmark
  call MPI_ALLREDUCE(times,global_times,6,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,mpierr)
  state%boundary_counts=state%boundary_counts+global_counts([6,7,2,8,9])
  state%boundary_weights=state%boundary_weights+total(5:9)
  fractions=0.d0
  if(global_counts(8)+global_counts(2)>0)fractions(1)=real(global_counts(8),8)/(global_counts(8)+global_counts(2))
  if(global_counts(6)>0)fractions(2)=real(global_counts(8),8)/global_counts(6)
  if(total(8)+total(7)>0.d0)fractions(3)=total(8)/(total(8)+total(7))
  if(total(5)>0.d0)fractions(4)=total(8)/total(5)
  if(global_counts(1)==0) glo=0.d0
  seconds=MPI_WTIME()-t0;state%elapsed=state%elapsed+seconds
  if(sim%my_id==0) then
    write(state%step_unit,'(I10,4ES24.15,7I12,7ES24.15,2I12,5ES24.15)')step,start_time,reaction_time,state%profile_time, &
      start_time-state%profile_time,global_counts(:7),total(:4),glo,ghi,seconds,min_capacity,global_times(:5)
    write(state%boundary_unit,'(6I12,10ES25.16E3)')step,global_counts([6,7,2,8,9]),total(5:9),fractions,global_times(6)
    flush(state%boundary_unit)
    flush(state%step_unit)
  endif
end subroutine

! Full event geometry is opt-in for successful vetoes; fatal attempts always retain it.
subroutine boundary_record_header(unit)
  integer,intent(in)::unit
  write(unit,'(A)') '# step rank marker lifetime birth original_element original_s original_t record14 U tau time source_R source_Z source_phi source_vR source_vZ source_vphi source_s source_t source_element GC_R GC_Z GC_phi locator_status locator_element reason source_winding gc_winding source_distance_lower source_distance_upper GC_distance_lower GC_distance_upper wall_element wall_side'
end subroutine
subroutine write_boundary_record(unit,sim,step,event,g)
  integer,intent(in)::unit,step,g
  class(particle_sim),intent(in)::sim
  type(ionization_event),intent(in)::event
  associate(p=>sim%groups(g)%particles(event%marker),e=>event%evidence)
  write(unit,'(*(G0,1X))')step,sim%my_id,event%marker,p%i_life,p%t_birth,p%i_elm,p%st, &
    event%record,event%uniform,event%tau,event%time,event%source%x,event%source%v,event%source%st, &
    event%source%i_elm,e%gc_x,e%locator_status,e%locator_element,e%reason,e%source_winding,e%gc_winding, &
    e%source_distance,e%gc_distance,e%wall_element,e%wall_side
  end associate
end subroutine

subroutine report_gk_adas_ionization(sim,state)
  class(particle_sim), intent(in) :: sim
  type(gk_adas_ionization_state), intent(inout) :: state
  if(.not.state%enabled) return
  call report_gk_neutral_ionization(sim,state%conversion)
  if(sim%my_id==0)then
    write(*,*) 'GK boundary committed Poisson/wall-first/converted/outside/fatal attempts=',state%boundary_counts
    write(*,*) 'GK boundary committed physical weights in same order=',state%boundary_weights
  endif
  if(sim%my_id==0) write(*,'(A,2ES24.15)') 'GK ionization UNAPPLIED electron-energy loss [J], selection seconds=', &
    state%conversion%global_totals(1)*state%binding_eV*EL_CHG,state%elapsed
end subroutine
! Collective ONLY after the caller has established a nonzero global status.
subroutine capture_preflight_failure(sim,state,registry,events,step,status,start_time,dt,substep,phase,counts,totals)
  use omp_lib,only:omp_get_thread_num
  use iso_fortran_env,only:error_unit
  class(particle_sim),intent(in)::sim
  type(gk_adas_ionization_state),intent(in)::state
  type(particle_slot_registry),intent(in)::registry
  type(ionization_event),intent(in)::events(:)
  integer,intent(in)::step,status,phase,counts(:)
  real*8,intent(in)::start_time,dt,substep,totals(:)
  integer::u,ios,err,closeerr,k,g,mpierr,nrank,field_error,summary_error
  integer,allocatable::errors(:)
  character(len=160)::file
  err=0;field_error=0;summary_error=0;g=state%conversion%neutral_group
  write(file,'(A,I5.5,A,I8.8,A)')'gk_failure_rank',sim%my_id,'_step',step,'.txt'
  open(newunit=u,file=trim(file),status='replace',action='write',iostat=ios)
  if(ios/=0)then
    err=abs(ios)
  else
    write(u,'(A,7I12)',iostat=ios)'rank thread step global_status neutral_group events phase ', &
      sim%my_id,omp_get_thread_num(),step,status,g,size(events),phase
    call keep_error(ios,err)
    write(u,'(A,*(ES26.17E3,1X))',iostat=ios)'start_dt_substep_profile_time ',start_time,dt,substep,state%profile_time
    call keep_error(ios,err)
    write(u,'(A,*(I12,1X))',iostat=ios)'counts ',counts
    call keep_error(ios,err)
    write(u,'(A,*(ES26.17E3,1X))',iostat=ios)'attempted_weights ',totals
    call keep_error(ios,err)
    write(u,'(A,4I12)',iostat=ios)'ion_electron_groups_free_slots ',state%conversion%ion_group, &
      state%conversion%electron_group,registry%pool(state%conversion%ion_group)%n_free, &
      registry%pool(state%conversion%electron_group)%n_free
    call keep_error(ios,err)
    write(u,'(A,3ES26.17E3)',iostat=ios)'masses_ion_electron_neutral_AMU ', &
      sim%groups(state%conversion%ion_group)%mass,sim%groups(state%conversion%electron_group)%mass,sim%groups(g)%mass
    call keep_error(ios,err)
    do k=1,size(events)
      call write_preflight_event(u,sim,g,events(k),ios)
      call keep_error(ios,err)
    enddo
    flush(u,iostat=ios);call keep_error(ios,err)
    close(u,iostat=closeerr);call keep_error(closeerr,err)
  endif
  ! Capture the actual rank's fields when it owns a rejected event. Rank0 also
  ! retains a reference, including in capacity/empty-local-rank failure tests.
  if(sim%my_id==0.or.size(events)>0)then
    write(file,'(A,I5.5,A,I8.8,A)')'gk_failure_rank',sim%my_id,'_step',step,'.bin'
    call write_preflight_field_capture(sim,state,trim(file),field_error)
    call keep_error(field_error,err)
  endif
  if(state%diagnostics)then
    flush(state%sample_unit,iostat=ios);call keep_error(ios,err)
  endif
  call MPI_COMM_SIZE(MPI_COMM_WORLD,nrank,mpierr)
  allocate(errors(nrank))
  call MPI_GATHER(err,1,MPI_INTEGER,errors,1,MPI_INTEGER,0,MPI_COMM_WORLD,mpierr)
  if(sim%my_id==0)then
    write(file,'(A,I8.8,A)')'gk_failure_io_step',step,'.txt'
    open(newunit=u,file=trim(file),status='replace',action='write',iostat=ios)
    if(ios==0)then
      write(u,'(A,*(I12,1X))',iostat=ios)'rank_order_IO_status ',errors
      call keep_error(ios,summary_error)
      flush(u,iostat=ios);call keep_error(ios,summary_error)
      close(u,iostat=ios);call keep_error(ios,summary_error)
    else
      summary_error=abs(ios)
    endif
    write(error_unit,*)'GK FAILURE CAPTURE rank IO statuses=',errors,' summary IO status=',summary_error
    flush(error_unit,iostat=ios)
  endif
  ! Empty-event ranks take exactly the same collectives. No rank may abort until
  ! the per-rank files, field captures and root I/O summary have completed.
  call MPI_BARRIER(MPI_COMM_WORLD,mpierr)
contains
  subroutine keep_error(code,first)
    integer,intent(in)::code
    integer,intent(inout)::first
    if(first==0.and.code/=0)first=abs(code)
  end subroutine
end subroutine

subroutine write_preflight_event(u,sim,g,event,ios)
  integer,intent(in)::u,g
  class(particle_sim),intent(in)::sim
  type(ionization_event),intent(in)::event
  integer,intent(out)::ios
  integer::j
  type(gc_boundary_evidence)::e
  j=event%marker;e=event%evidence
  write(u,'(A,5I12)',iostat=ios)'event_slot_validation_position_detail_wall_reason ', &
    j,e%validation_code,e%position_detail,e%reason,event%source%i_elm
  if(ios/=0)return
  write(u,'(A,*(ES26.17E3,1X))',iostat=ios)'U_tau_event_time ',event%uniform,event%tau,event%time
  if(ios/=0)return
  write(u,'(A,*(ES26.17E3,1X))',iostat=ios)'rate_record14 ',event%record
  if(ios/=0)return
  select type(q=>sim%groups(g)%particles)
  type is(particle_kinetic_leapfrog)
    write(u,'(A,3I12,*(ES26.17E3,1X))',iostat=ios)'original_element_charge_lifetime_birth_weight_x_v_st ', &
      q(j)%i_elm,q(j)%q,q(j)%i_life,real(q(j)%t_birth,8),q(j)%weight,q(j)%x,q(j)%v,q(j)%st
  end select
  if(ios/=0)return
  write(u,'(A,3I12,*(ES26.17E3,1X))',iostat=ios)'reaction_element_charge_lifetime_birth_weight_x_v_st ', &
    event%source%i_elm,event%source%q,event%source%i_life,real(event%source%t_birth,8),event%source%weight, &
    event%source%x,event%source%v,event%source%st
  if(ios/=0)return
  write(u,'(A,2I12,*(ES26.17E3,1X))',iostat=ios)'GC_locator_status_element_x_st ', &
    e%locator_status,e%locator_element,e%gc_x,e%gc_st
  if(ios/=0)return
  write(u,'(A,4L3)',iostat=ios)'available_sourceB_GCB_velocity_energy ', &
    e%have_source_B,e%have_gc_B,e%have_velocity,e%have_energy
  if(ios/=0)return
  write(u,'(A,*(ES26.17E3,1X))',iostat=ios)'source_B_gc_B_vpar_mu_v2_perp2_En_Ei ', &
    e%source_B,e%gc_B,e%vpar,e%mu,e%v2,e%perp2,e%source_energy,e%ion_energy
  if(ios/=0)return
  write(u,'(A,4I12,*(ES26.17E3,1X))',iostat=ios)'source_GC_winding_wall_element_side_distance_bounds ', &
    e%source_winding,e%gc_winding,e%wall_element,e%wall_side,e%source_distance,e%gc_distance
end subroutine

! Versioned native stream: all write/flush/close statuses are checked. Unlike
! export_restart, this failure-only writer has no STOP path or unchecked HDF call.
! It is a deterministic event/field replay capture, NOT a whole-population restart.
subroutine write_preflight_field_capture(sim,state,filename,ios)
  use phys_module,only:F0,central_density,central_mass,B_scale_factor,R_geo,Z_geo,tstep,treat_axis,mode,find_RZ_nearby_tol,find_RZ_nearby_iter
  class(particle_sim),intent(in)::sim
  type(gk_adas_ionization_state),intent(in)::state
  character(len=*),intent(in)::filename
  integer,intent(out)::ios
  integer::u,j,e,closeerr
  open(newunit=u,file=filename,status='replace',access='stream',form='unformatted',action='write',iostat=ios)
  if(ios/=0)return
  write(u,iostat=ios)'GKPF0001',sim%fields%node_list%n_nodes,sim%fields%element_list%n_elements, &
    shape(sim%fields%node_list%node(1)%x),shape(sim%fields%node_list%node(1)%values), &
    shape(state%profiles%node(1)%values),sim%fields%node_list%n_dof,merge(1,0,treat_axis), &
    merge(1,0,sim%fields%static),merge(1,0,sim%fields%flag_zero_dpsidt),mode,find_RZ_nearby_iter
  if(ios/=0)goto 900
  write(u,iostat=ios)F0,central_density,central_mass,B_scale_factor,R_geo,Z_geo,sim%t_norm,tstep,sim%time,state%profile_time,find_RZ_nearby_tol
  if(ios/=0)goto 900
  do j=1,sim%fields%node_list%n_nodes
    associate(n=>sim%fields%node_list%node(j))
      write(u,iostat=ios)n%x,n%values,n%deltas,n%boundary,n%index,merge(1,0,n%axis_node),n%axis_dof, &
        n%parents,n%parent_elem,n%ref_lambda,n%ref_mu,merge(1,0,n%constrained), &
        state%profiles%node(j)%values,state%profiles%node(j)%deltas
    end associate
    if(ios/=0)goto 900
  enddo
  do e=1,sim%fields%element_list%n_elements
    associate(el=>sim%fields%element_list%element(e))
      write(u,iostat=ios)el%vertex,el%neighbours,el%size,el%father,el%n_sons,el%n_gen,el%sons,el%contain_node,el%nref
    end associate
    if(ios/=0)goto 900
  enddo
  write(u,iostat=ios)'GKPF_END'
  if(ios/=0)goto 900
  flush(u,iostat=ios)
900 continue
  close(u,iostat=closeerr)
  if(ios==0)ios=closeerr
end subroutine

end module mod_gk_adas_ionization
