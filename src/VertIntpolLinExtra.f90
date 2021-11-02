! This subroutine makes linear interpolation from a given array of values
! It additionally does some simple extrapolation if the value is outside the
! given range!
! Input: XARR(xmax): array of nodes (e.g. heights) in ascending order
!	 XVAL(xmax): array of values at nodes
!        xmax: numbers of nodes
!	 x: selected point to be interpolated (or extrapolated) onto
! Output: y: value at x

subroutine vertintpollinextra(xarr,xval,xmax,x,y)
implicit none

integer xmax
real xarr(xmax),xval(xmax),x,y
integer i
real x0,x1,y0,y1

! Do some initialisation:
x0=-999.
x1=-999.
y0=-999.
y1=-999.
y=-999.

! Search for lower and upper bounds:
if (xmax.lt.2) then
 stop 'WRONG INPUT'
elseif (xmax.eq.2) then
 do i=1,xmax-1
  if (x.ge.xarr(i).and.x.le.xarr(i+1)) then
   x0=xarr(i)
   x1=xarr(i+1)
   y0=xval(i)
   y1=xval(i+1)
  endif
 enddo
else
 do i=1,xmax-1
  if (i.eq.xmax-1) then
   if (x.ge.xarr(i).and.x.le.xarr(i+1)) then
    x0=xarr(i)
    x1=xarr(i+1)
    y0=xval(i)
    y1=xval(i+1)
   endif
  else
   if (x.ge.xarr(i).and.x.lt.xarr(i+1)) then
    x0=xarr(i)
    x1=xarr(i+1)
    y0=xval(i)
    y1=xval(i+1)
   endif
  endif
 enddo
endif

if (x0.ne.(-999.).and.x1.ne.(-999.).and.y0.ne.(-999.).and.y1.ne.(-999.)) then
! Interpolation is needed:
 y=y0+((y1-y0)/(x1-x0))*(x-x0)
else
! Extrapolation is needed:
 if (x.LT.xarr(1)) then
    x0=xarr(1)
    x1=xarr(2)
    y0=xval(1)
    y1=xval(2)
    y=y0+((y1-y0)/(x1-x0))*(x-x0)
 elseif (x.GT.xarr(xmax)) then
    x0=xarr(xmax-1)
    x1=xarr(xmax)
    y0=xval(xmax-1)
    y1=xval(xmax)
    y=y0+((y1-y0)/(x1-x0))*(x-x0)
 endif 
endif
!print*, 'x,y=',x,y
!do i=1,xmax
! print*, i,xarr(i),xval(i)
!enddo
return
end subroutine






