! Conservative point classification against a CLOSED, oriented cubic R,Z wall.
! Used only after a selected conversion's ordinary locator reports a wall exit.
! No particle movement, tolerance change, RNG, MPI, or element-location recovery.
module mod_gk_gc_boundary
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use data_structure, only: type_node_list,type_element_list,n_order,n_coord_tor
use mod_interp, only: interp_RZ
use mod_gk_neutral_trajectory, only: boundary_sides
implicit none
private
public :: gc_boundary_geometry, build_gc_boundary_geometry, boundary_winding, boundary_distance_bounds
integer, parameter :: max_depth=32, max_pieces=65536
type :: gc_boundary_geometry
  logical :: valid=.false.
  integer :: n_nodes=0,n_elements=0
  real*8, allocatable :: control(:,:,:) ! R,Z; four Bezier controls; physical sides
  integer, allocatable :: element(:),side(:)
end type
contains
subroutine face_data(nodes,elements,e,side,u,x,d,ok)
  type(type_node_list),intent(in)::nodes
  type(type_element_list),intent(in)::elements
  integer,intent(in)::e,side
  real*8,intent(in)::u
  real*8,intent(out)::x(2),d(2)
  logical,intent(out)::ok
  real*8::s,t,rs,rt,zs,zt,jac
  select case(side)
  case(1);s=u;t=0.d0
  case(2);s=1.d0;t=u
  case(3);s=1.d0-u;t=1.d0
  case(4);s=0.d0;t=1.d0-u
  end select
  call interp_RZ(nodes,elements,e,s,t,x(1),rs,rt,x(2),zs,zt)
  select case(side)
  case(1);d=[rs,zs]
  case(2);d=[rt,zt]
  case(3);d=[-rs,-zs]
  case(4);d=[-rt,-zt]
  end select
  jac=rs*zt-rt*zs
  ok=all(ieee_is_finite([x,d,jac])).and.jac>0.d0.and.x(1)>0.d0.and.norm2(d)>0.d0
end subroutine

subroutine build_gc_boundary_geometry(nodes,elements,geometry)
  type(type_node_list),intent(in)::nodes
  type(type_element_list),intent(in)::elements
  type(gc_boundary_geometry),intent(out)::geometry
  integer::e,s,n,k,j,incoming,outgoing
  logical::sides(4),ok
  real*8::a(2),b(2),da(2),db(2),mid(2),dm(2)
  ! The current particle mesh has static axisymmetric cubic geometry. Unsupported
  ! geometry disables the veto; it never prevents ordinary valid conversions.
  if(n_order/=3.or.n_coord_tor/=1) return
  geometry%n_nodes=nodes%n_nodes;geometry%n_elements=elements%n_elements
  n=0
  do e=1,elements%n_elements
    if(any(elements%element(e)%vertex<1).or.any(elements%element(e)%vertex>nodes%n_nodes))return
    sides=boundary_sides(nodes,elements,e)
    if(any(sides.neqv.(elements%element(e)%neighbours==0)))return
    n=n+count(sides)
  enddo
  if(n<3)return
  allocate(geometry%control(2,4,n),geometry%element(n),geometry%side(n))
  k=0
  do e=1,elements%n_elements
    sides=boundary_sides(nodes,elements,e)
    do s=1,4
      if(.not.sides(s))cycle
      call face_data(nodes,elements,e,s,0.d0,a,da,ok);if(.not.ok)return
      call face_data(nodes,elements,e,s,1.d0,b,db,ok);if(.not.ok)return
      call face_data(nodes,elements,e,s,.5d0,mid,dm,ok);if(.not.ok)return
      k=k+1;geometry%control(:,:,k)=reshape([a,a+da/3.d0,b-db/3.d0,b],[2,4])
      if(.not.all(ieee_is_finite(geometry%control(:,:,k))))return
      geometry%element(k)=e;geometry%side(k)=s
    enddo
  enddo
  ! Require exact geometric closure, including duplicate node IDs at seams.
  ! Pinched/branched boundaries are ambiguous and cannot authorize a veto.
  do k=1,n
    incoming=0;outgoing=0
    do j=1,n
      if(all(geometry%control(:,1,k)==geometry%control(:,4,j)))incoming=incoming+1
      if(all(geometry%control(:,4,k)==geometry%control(:,1,j)))outgoing=outgoing+1
    enddo
    if(incoming/=1.or.outgoing/=1)return
  enddo
  geometry%valid=.true.
end subroutine

pure subroutine bisect_curve(c,left,right)
  real*8,intent(in)::c(2,4)
  real*8,intent(out)::left(2,4),right(2,4)
  real*8::a(2),b(2),d(2),ab(2),bd(2),mid(2)
  a=.5d0*(c(:,1)+c(:,2));b=.5d0*(c(:,2)+c(:,3));d=.5d0*(c(:,3)+c(:,4))
  ab=.5d0*(a+b);bd=.5d0*(b+d);mid=.5d0*(ab+bd)
  left=reshape([c(:,1),a,ab,mid],[2,4]);right=reshape([mid,bd,d,c(:,4)],[2,4])
end subroutine

recursive subroutine winding_piece(c,q,guard,depth,pieces,angle,ok)
  real*8,intent(in)::c(2,4),q(2),guard
  integer,intent(in)::depth
  integer,intent(inout)::pieces
  real*8,intent(out)::angle
  logical,intent(out)::ok
  real*8::lo(2),hi(2),a(2),b(2),left(2,4),right(2,4),al,ar
  angle=0.d0;ok=.false.;pieces=pieces+1
  if(pieces>max_pieces)return
  lo=minval(c,dim=2);hi=maxval(c,dim=2)
  if(any(q<lo-guard).or.any(q>hi+guard))then
    ! The point is separated from the entire convex control hull. Deforming this
    ! cubic to its chord avoids the point, preserving its winding contribution.
    a=c(:,1)-q;b=c(:,4)-q
    angle=atan2(a(1)*b(2)-a(2)*b(1),dot_product(a,b))
    ok=ieee_is_finite(angle);return
  endif
  if(depth>=max_depth)return ! Boundary-near, unresolved or numerical ambiguity.
  call bisect_curve(c,left,right)
  call winding_piece(left,q,guard,depth+1,pieces,al,ok);if(.not.ok)return
  call winding_piece(right,q,guard,depth+1,pieces,ar,ok);if(.not.ok)return
  angle=al+ar
end subroutine

subroutine boundary_winding(geometry,q,winding,ok)
  type(gc_boundary_geometry),intent(in)::geometry
  real*8,intent(in)::q(2)
  integer,intent(out)::winding
  logical,intent(out)::ok
  integer::k,pieces
  real*8::angle,total,correction,y,t,guard,turns,pi
  winding=0;ok=.false.
  if(.not.geometry%valid.or..not.all(ieee_is_finite(q)))return
  guard=512.d0*epsilon(1.d0)*max(1.d0,maxval(abs(q)),maxval(abs(geometry%control)))
  total=0.d0;correction=0.d0;pieces=0
  do k=1,size(geometry%element)
    call winding_piece(geometry%control(:,:,k),q,guard,0,pieces,angle,ok)
    if(.not.ok)return
    y=angle-correction;t=total+y;correction=(t-total)-y;total=t
  enddo
  pi=acos(-1.d0);turns=total/(2.d0*pi)
  winding=nint(turns)
  ok=abs(turns-real(winding,8))<=1024.d0*epsilon(1.d0)*max(1,pieces)
  ! A normal outer boundary is CCW; hole boundaries are clockwise. Interior has
  ! winding one and exterior/hole zero. Other windings do not authorize a veto.
  ok=ok.and.(winding==0.or.winding==1)
end subroutine

pure real*8 function box_distance(c,q)result(d)
  real*8,intent(in)::c(2,4),q(2)
  d=norm2(max(0.d0,max(minval(c,dim=2)-q,q-maxval(c,dim=2))))
end function

recursive subroutine distance_piece(c,q,tolerance,depth,best,lower,pieces)
  real*8,intent(in)::c(2,4),q(2),tolerance
  integer,intent(in)::depth
  real*8,intent(inout)::best
  real*8,intent(out)::lower
  integer,intent(inout)::pieces
  real*8::left(2,4),right(2,4),a,b
  pieces=pieces+1;lower=box_distance(c,q)
  best=min(best,norm2(c(:,1)-q),norm2(c(:,4)-q))
  if(lower>=best-tolerance.or.depth>=max_depth.or.pieces>max_pieces)return
  call bisect_curve(c,left,right)
  best=min(best,norm2(left(:,4)-q))
  call distance_piece(left,q,tolerance,depth+1,best,a,pieces)
  call distance_piece(right,q,tolerance,depth+1,best,b,pieces)
  lower=min(a,b)
end subroutine

subroutine boundary_distance_bounds(geometry,q,lower,upper,element,side)
  type(gc_boundary_geometry),intent(in)::geometry
  real*8,intent(in)::q(2)
  real*8,intent(out)::lower,upper
  integer,intent(out)::element,side
  integer::k,pieces
  real*8::lo,old_best
  lower=-1.d0;upper=-1.d0;element=0;side=0
  if(.not.geometry%valid.or..not.all(ieee_is_finite(q)))return
  upper=huge(1.d0);lower=huge(1.d0);pieces=0
  do k=1,size(geometry%element)
    old_best=upper
    ! This 0.1-nm target is ONLY a diagnostic distance bound, never a classification
    ! or intersection tolerance. Finite depth/work limits retain honest bounds.
    call distance_piece(geometry%control(:,:,k),q,1.d-10,0,upper,lo,pieces)
    lower=min(lower,lo)
    if(upper<old_best)then
      element=geometry%element(k);side=geometry%side(k)
    endif
  enddo
end subroutine
end module
