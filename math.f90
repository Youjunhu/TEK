module interpolate_module
  use constants,only:p_, one
  implicit none
  private
  public linear_2d_interpolate_kernel, linear_2d_interpolate, linear_2d_interpolate0, linear_1d_interpolate, &
       & linear_1d_interpolate_nonuniform, locate
contains


  
  pure subroutine locate(m,x,dx,xval,i) !uniform grid is assumed
    use constants,only:p_
    implicit none
    integer, intent(in) :: m
    real(p_),intent(in) :: x(m),  dx,  xval
    integer,intent(out) :: i

    i = floor(one+(xval-x(1))/dx) 
    if(i==0) i=1
    if(i==m) i=m-1

  end subroutine locate

 pure subroutine linear_2d_interpolate(nx,nz,xarray,zarray,psi,x,z,psival)  !uniform xarray and zarray are assumed
    implicit none
    integer,intent(in):: nx,nz
    real(p_),intent(in):: xarray(nx),zarray(nz),psi(nx,nz)
    real(p_),intent(in):: x,z
    real(p_),intent(out)::psival
    real(p_):: dx,dz,t1,t2,slope
    integer:: i,j ,ii,jj

    dx = xarray(2)-xarray(1)
    i = floor(one+(x-xarray(1))/dx)

    dz = zarray(2)-zarray(1)
    j = floor(one+(z-zarray(1))/dz)

    if(i.ge.nx) i=nx-1
    if(j.ge.nz) j=nz-1
    if(i.le.1) i=1 
    if(j.le.1) j=1 
    slope = (psi(i+1,j)-psi(i,j))/dx
    t1 = psi(i,j)+slope*(x-xarray(i))
    slope = (psi(i+1,j+1)-psi(i,j+1))/dx
    t2 = psi(i,j+1)+slope*(x-xarray(i))
    slope = (t2-t1)/dz
    psival = t1+slope*(z-zarray(j))
  end subroutine linear_2d_interpolate
  
 pure subroutine linear_2d_interpolate0(nx,nz,xarray,zarray,dx,dz,psi,x,z,i,j,psival)  !uniform xarray and zarray are assumed
    use constants,only: p_, one
    implicit none
    integer,intent(in) :: nx,nz
    real(p_),intent(in) :: xarray(nx), zarray(nz), dx, dz, psi(nx,nz), x, z
    integer,intent(in) :: i,j
    real(p_),intent(out) :: psival
    real(p_) :: t1,t2,slope

    slope = (psi(i+1,j)-psi(i,j))/dx
    t1 = psi(i,j)+slope*(x-xarray(i))
    slope = (psi(i+1,j+1)-psi(i,j+1))/dx
    t2 = psi(i,j+1)+slope*(x-xarray(i))
    slope = (t2-t1)/dz
    psival = t1+slope*(z-zarray(j))
  end subroutine linear_2d_interpolate0
  
  pure  subroutine linear_2d_interpolate_kernel(x1a,x2a,ya,x1,x2,y)
    real(p_),intent(in) :: x1a(2), x2a(2), ya(2,2), x1, x2
    real(p_),intent(out) :: y
    real(p_) :: ytmp(2),slope
    integer :: j

    do j=1,2
       slope=(ya(2,j)-ya(1,j))/(x1a(2)-x1a(1))
       ytmp(j)=ya(1,j)+slope*(x1-x1a(1))
    enddo
    slope=(ytmp(2)-ytmp(1))/(x2a(2)-x2a(1))
    y=ytmp(1)+slope*(x2-x2a(1))

  end subroutine linear_2d_interpolate_kernel


  pure subroutine linear_1d_interpolate(n, x, y, xval, yval)
    use constants, only: p_, one
    implicit none
    integer, intent(in) :: n
    real(p_), intent(in) :: x(n), y(n), xval
    real(p_), intent(out) :: yval
    real(p_) :: dx, slope
    integer :: i

    dx = x(2) - x(1)
    i = floor(one + (xval-x(1))/dx) !uniform xarray is assumed

    if(i==n) then
       yval = y(n)
       return
    endif
    
    slope = (y(i+1)-y(i))/(x(i+1)-x(i))
    yval = y(i) + slope*(xval-x(i))
  end subroutine linear_1d_interpolate

 pure subroutine linear_1d_interpolate_nonuniform(n, x, y, xval, yval)  !non-uniform x array
    use constants, only: p_, one
    implicit none
    integer, intent(in) :: n
    real(p_), intent(in) :: x(n),y(n)
    real(p_), intent(in) :: xval
    real(p_), intent(out) :: yval
    real(p_) :: slope
    integer :: i

    if(xval.ge.x(n) ) then
       i=n-1
    elseif(xval.le.x(1)) then
       i=1
    else
       call location(n, x, xval, i)
    endif

    slope = (y(i+1)-y(i))/(x(i+1)-x(i))
    yval = y(i)+slope*(xval-x(i))
  end subroutine linear_1d_interpolate_nonuniform


  pure  subroutine location(n,x,xval,k) !use bisection method to locate xval in an array
    !return k (xval is located between x(k) and x(k+1)
    use constants,only:p_
    implicit none
    integer,intent(in):: n
    real(p_),intent(in):: x(n),xval
    integer,intent(out)::k
    integer:: kl,ku,km

!!$    if(xval.gt.x(n) ) then
!!$       write(*,*) "***warning****, x provided is not in the range"
!!$       k=n-1
!!$       return
!!$    elseif(xval.lt.x(1)) then
!!$       write(*,*) "***warning****, x provided is not in the range"
!!$       k=1
!!$       return
!!$    endif
    kl=1
    ku=n
30  if(ku-kl .gt. 1) then  !use bisection method to search location of theta
       km=(ku+kl)/2
       if((x(n).ge.x(1)).eqv.(xval.ge.x(km))) then
          kl=km
       else
          ku=km
       endif
       goto 30
    endif
    k=kl
  end subroutine location



end module interpolate_module

module math
contains

real(p_)  function random_yj(seed) result (z) !return a random number uniform distributed in [0:1)
  !linear congruental method to genereate random number
  !This corresponds to Park and Miller's choice implemented using Schrange's algorithm to aviod integer overflow
  !refer to R. Fitzpatrick's book "Computational physics, an introduction course" for the details
  use constants, only: p_
  implicit none
  integer, intent(in) :: seed
  integer, parameter :: a = 16807, m=2147483647 !m=2^31-1,c=0, this choice is called Park and Miller method
  integer, parameter :: q = 127773 !q=m/a
  integer, parameter :: r = 2836 !r=mod(m,a)
  real(p_), parameter :: RANDMAX = 2147483646._p_
  integer, save :: next = 1

  if (seed .ne.0) next=seed
  next = a*mod(next,q)-r*(next/q)
  if(next<0) next=next+m
  z=next/RANDMAX
end function random_yj



  subroutine arc_length(x_contour,z_contour,np,dl)
    !calculate the poloidal arc length between neighbour points on a contour line.
    use constants,only: p_
    implicit none
    integer,intent(in) :: np
    real(p_),intent(in) :: x_contour(np), z_contour(np) 
    real(p_),intent(out) :: dl(np-1)
    integer :: i, i_plus_one, i_plus_two, i_minus_one
    real(p_) :: x(4), z(4)

    do i=1,np-1
       i_plus_one=i+1  !i_plus_one indicates the right point
       i_minus_one=i-1 !i_minus_one indicates the left point
       i_plus_two=i+2
       if (i == 1)  i_minus_one=np-1 !deal with boundary points
       if (i == np-1) i_plus_two=2 !deal with boundary points

       x(1)=x_contour(i_minus_one)
       x(2)=x_contour(i)
       x(3)=x_contour(i_plus_one)
       x(4)=x_contour(i_plus_two)

       z(1)=z_contour(i_minus_one)
       z(2)=z_contour(i)
       z(3)=z_contour(i_plus_one)
       z(4)=z_contour(i_plus_two)

       !call arc_between_two_points(x,z,dl(i))
       !use simple formula to calculate the arc length:
       dl(i) = sqrt((x_contour(i)-x_contour(i+1))**2+(z_contour(i)-z_contour(i+1))**2) 
    enddo

  end subroutine arc_length

  subroutine   arc_between_two_points(x,z,dl)
    !calculate the arc length between point (x(2),z(2)) and point (x(3),z(3))
    use constants,only:p_
    use constants,only:one,two
    implicit none
    real(p_),intent(in):: x(4),z(4)
    real(p_),intent(out):: dl
    real(p_):: ds,a_length,b_length
    real(p_):: dot_a_and_ds,dot_b_and_ds, cos_tha,cos_thb,m1,m2

    !ds is the length of straight-line segment passing through (x(2),z(2)) and (x(3),z(3))
    ds=sqrt((x(3)-x(2))**2+(z(3)-z(2))**2) 

    a_length=sqrt((x(3)-x(1))**2+(z(3)-z(1))**2)
    b_length=sqrt((x(4)-x(2))**2+(z(4)-z(2))**2)
    dot_a_and_ds=(x(3)-x(1))*(x(3)-x(2)) &
         +(z(3)-z(1))*(z(3)-z(2))
    dot_b_and_ds=(x(4)-x(2))*(x(3)-x(2)) &
         +(z(4)-z(2))*(z(3)-z(2))
    cos_tha=dot_a_and_ds/(a_length*ds)
    cos_thb=dot_b_and_ds/(b_length*ds)

    m1=sqrt(one-cos_tha**2)/cos_tha 
    m2=sqrt(one-cos_thb**2)/cos_thb
    !the value of m1 and m2 should be positive for most cases
    dl=ds*(one+(two*m1**2+two*m2**2+m1*m2)/30._p_) !calculate arc length using Eq. (5.38) in  S. Jardin's book. Here I assume that the dot product of the slope is negative, so the -m1*m2 term is replaced with +abs(slope1)*abs(slope2), need checking the correctness for general case
    !dl=ds*(1._p_+0.) !use linear function to approximate the arc length
  end subroutine arc_between_two_points

  subroutine ZGETRS_wrapper(kn, matrix, ipiv, rhs_dft, solution_dft)
    !solve the field equation for a single toroidal harmonic
    use constants, only: p_
    implicit none
    integer, intent(in) :: kn !index of the toroidal harmonic
    complex(p_), intent(in) :: matrix(:,:,0:) !LU factorization of the radial coefficient matrix
    integer, intent(in) :: ipiv(:,0:) 
    complex(p_), intent(in):: rhs_dft(:)
    complex(p_), intent(out):: solution_dft(:)
    complex(p_) :: s(size(rhs_dft),1)
    integer:: info, n

    n = size(rhs_dft)
    s(:,1) = rhs_dft(:)
    call ZGETRS("N", n, 1, matrix(:,:,kn), n, IPIV(:,kn), s, n, INFO) !solve using the LU factorization computed by ZGETRF.
    !call svd_back_substitution(s(:,1),kn) !solve using the SVD computed by ZGESDD, the results agree with that given by ZGETRS.
    solution_dft=s(:,1)
  end subroutine ZGETRS_wrapper


  subroutine srcbes(biz,gam0,gam1)
    use constants,only:p_
    implicit none
    REAL(p_) :: t1,t2,biz,gam0,gam1
    !.....Calculates gamma nought and gamma 1. (Abramowitz and Stegun).
446 if (biz.gt.3.75d0) go to 148
    t1=(biz/3.75d0)**2
    t2=exp(-biz)
    gam0=t2*((((((.0045813d0*t1+.0360768d0)*t1+.2659732d0)*t1+ &
         1.2067492d0)*t1+3.0899424d0)*t1+3.5156229d0)*t1+1.d0)
    gam1=t2*biz*((((((.00032411d0*t1+.00301532d0)*t1+.02658733d0) &
         *t1+.15084934d0)*t1+.51498869d0)*t1+.87890594d0)*t1+.5d0)
    go to 149
148 t2=1.d0/sqrt(biz)
    t1=3.75d0/biz
    gam0=t2*((((((((.00392377d0*t1-.01647633d0)*t1+.02635537d0) &
         *t1-.02057706d0)*t1+.00916281d0)*t1-.00157565d0)*t1+ &
         .00225319d0)*t1+.01328592d0)*t1+.39894228d0)
    gam1=t2*((((((((-.00420059d0*t1+.01787654d0)*t1-.02895312d0) &
         *t1+.02282967d0)*t1-.01031555d0)*t1+.00163801d0)*t1- &
         .00362018d0)*t1-.03988024d0)*t1+.39894228d0)
149 continue
    return
  end subroutine srcbes

  !I have verified that gam0 obtained by calling srcbes(x,gam0,gam1) is equal to bessi0(x)*exp(-x)
  FUNCTION bessi0(x) ! the 0th modified Bessel function of the first kind.
    use constants,only:p_
    implicit none
    REAL(p_)::  bessi0,x
    REAL(p_):: ax
    real(p_):: p1,p2,p3,p4,p5,p6,p7,q1,q2,q3,q4,q5,q6,q7,q8,q9,y
    SAVE p1,p2,p3,p4,p5,p6,p7,q1,q2,q3,q4,q5,q6,q7,q8,q9
    DATA p1,p2,p3,p4,p5,p6,p7/1.0d0,3.5156229d0,3.0899424d0, &
         & 1.2067492d0,0.2659732d0,0.360768d-1,0.45813d-2/
    DATA q1,q2,q3,q4,q5,q6,q7,q8,q9/0.39894228d0,0.1328592d-1,&
         & 0.225319d-2,-0.157565d-2,0.916281d-2,-0.2057706d-1,0.2635537d-1, &
         & -0.1647633d-1,0.392377d-2/
    if (abs(x).lt.3.75) then
       y=(x/3.75)**2
       bessi0=p1+y*(p2+y*(p3+y*(p4+y*(p5+y*(p6+y*p7)))))
    else
       ax=abs(x)
       y=3.75/ax
       bessi0=(exp(ax)/sqrt(ax))*(q1+y*(q2+y*(q3+y*(q4+y*(q5+y*(q6+y* &
            &(q7+y*(q8+y*q9))))))))
    endif
  END FUNCTION bessi0
  !  (C) Copr. 1986-92 Numerical Recipes Software .

  subroutine cross_product_in_cartesian(ax,ay,az,bx,by,bz,cx,cy,cz)
    use constants,only:p_
    implicit none

    real(p_),intent(in):: ax,ay,az,bx,by,bz
    real(p_),intent(out)::cx,cy,cz

    cx=ay*bz-az*by
    cy=az*bx-ax*bz
    cz=ax*by-ay*bx
  end subroutine cross_product_in_cartesian


    elemental subroutine shift_toroidal(a, range) !shift "a" into the range [0:range)
    use constants,only:p_
    implicit none
    real(p_), intent(in) :: range !is positive
    real(p_), intent(inout) :: a

!!$ a=a-floor(a/range)*range

    ! a = mod(a,range)
    ! if(a<0) a = a + range

    a = modulo(a, range)
    if(a >= range) a = 0
  end subroutine shift_toroidal


  subroutine shift_to_minus_pi_positive_pi_range(a) !shift "a" into the range [-pi:pi]
    use constants,only:p_
    use constants,only: twopi,pi
    implicit none
    real(p_),intent(inout):: a
    integer:: ishift

    ishift=floor(a/twopi)
    a=a-ishift*twopi
    if(a>pi) a=a-twopi
  end subroutine shift_to_minus_pi_positive_pi_range


  subroutine one_dimensional_derivative(n, x, y, dydx)
    use constants, only: p_, zero,one,two,twopi,one_half
    implicit none

    integer,intent(in):: n
    real(p_),intent(in):: x(n),y(n)
    real(p_),intent(out):: dydx(n)
    real(p_):: tmp0,dx
    integer:: j

    dx=x(2)-x(1) !uniform interval is assumed

    do j=2,n-1 !use center difference scheme for inner points
       dydx(j)=(y(j+1)-y(j-1))/(two*dx)
    enddo

    !use linear interpolation to get the value  j=n
    tmp0=(y(n)-y(n-1))/dx
    dydx(n)=two*tmp0-dydx(n-1)
    !use linear interpolation to get the value j=1
    tmp0=(y(2)-y(1))/dx
    dydx(1)=two*tmp0-dydx(2)
  end subroutine one_dimensional_derivative


  subroutine calculate_determinant_complex(a,n,d)
    use constants ,only: p_
    implicit none
    integer:: n
    complex(p_)::a(n,n),d  
    integer::info,j,ipiv(n)

    ! Compute LU Factorization
    if ( p_ == kind(1.0e1) ) then   !cgetrf and zgetrf are programs in Lapack
       call cgetrf(n,n,a,n,ipiv,info)
    else
       call zgetrf(n,n,a,n,ipiv,info)
    endif

    !  compute determinant
    if ( info .ge. 0 ) then
       d = (1.0,0.0)
       do j=1,n
          d = d*a(j,j)
          if ( ipiv(j) /= j ) d=-d
       enddo
    else
       print *," *** Error in computing determinant"
       print *," info =",info
    endif
  end subroutine calculate_determinant_complex

  !C PNP1                                                                
  !C       http://www.ecse.rpi.edu/Homepages/wrf/Research/Short_Notes/pnpoly.html                                                                
  !C     ..................................................................
  !C                                                                       
  !C        SUBROUTINE PNPOLY                                              
  !C                                                                       
  !C        PURPOSE                                                        
  !C           TO DETERMINE WHETHER A POINT IS INSIDE A POLYGON            
  !C                                                                       
  !C        USAGE                                                          
  !C           CALL PNPOLY (PX, PY, XX, YY, N, INOUT )                     
  !C                                                                       
  !C        DESCRIPTION OF THE PARAMETERS                                  
  !C           PX      - X-COORDINATE OF POINT IN QUESTION.                
  !C           PY      - Y-COORDINATE OF POINT IN QUESTION.                
  !C           XX      - N LONG VECTOR CONTAINING X-COORDINATES OF         
  !C                     VERTICES OF POLYGON.                              
  !C           YY      - N LONG VECTOR CONTAING Y-COORDINATES OF           
  !C                     VERTICES OF POLYGON.                              
  !C           N       - NUMBER OF VERTICES IN THE POLYGON.                
  !C           INOUT   - THE SIGNAL RETURNED:                              
  !C                     -1 IF THE POINT IS OUTSIDE OF THE POLYGON,        
  !C                      0 IF THE POINT IS ON AN EDGE OR AT A VERTEX,     
  !C                      1 IF THE POINT IS INSIDE OF THE POLYGON.         
  !C                                                                       
  !C        REMARKS                                                        
  !C           THE VERTICES MAY BE LISTED CLOCKWISE OR ANTICLOCKWISE.      
  !C           THE FIRST MAY OPTIONALLY BE REPEATED, IF SO N MAY           
  !C           OPTIONALLY BE INCREASED BY 1.                               
  !C           THE INPUT POLYGON MAY BE A COMPOUND POLYGON CONSISTING      
  !C           OF SEVERAL SEPARATE SUBPOLYGONS. IF SO, THE FIRST VERTEX    
  !C           OF EACH SUBPOLYGON MUST BE REPEATED, AND WHEN CALCULATING   
  !C           N, THESE FIRST VERTICES MUST BE COUNTED TWICE.              
  !C           INOUT IS THE ONLY PARAMETER WHOSE VALUE IS CHANGED.         
  !C           THE SIZE OF THE ARRAYS MUST BE INCREASED IF N > MAXDIM      
  !C           WRITTEN BY RANDOLPH FRANKLIN, UNIVERSITY OF OTTAWA, 7/70.   
  !C                                                                       
  !C        SUBROUTINES AND FUNCTION SUBPROGRAMS REQUIRED                  
  !C           NONE                                                        
  !C                                                                       
  !C        METHOD                                                         
  !C           A VERTICAL LINE IS DRAWN THRU THE POINT IN QUESTION. IF IT  
  !C           CROSSES THE POLYGON AN ODD NUMBER OF TIMES, THEN THE        
  !C           POINT IS INSIDE OF THE POLYGON.                             
  !C                                                                       
  !C     ..................................................................
  !C                                                                       

  pure  SUBROUTINE PNPOLY(PX,PY,XX,YY,N,INOUT)
    use constants,only:p_
    implicit none
    integer,intent(in):: n
    integer,intent(inout):: inout
    real(p_),intent(in):: px,py
    REAL(p_),intent(in):: XX(N),YY(N)                                    
    integer:: i,j,maxdim
    REAL(p_):: X(n),Y(n), tmp
    LOGICAL MX,MY,NX,NY                                               
    !      INTEGER O                                                         
    !      OUTPUT UNIT FOR PRINTED MESSAGES                                 
    !      DATA O/6/                                                         

    !yj    MAXDIM=200
    MAXDIM=n
    IF(N.LE.MAXDIM)GO TO 6                                            
    !      WRITE(O,7)                                                        
7   FORMAT('0WARNING:',I5,' TOO GREAT FOR THIS VERSION OF PNPOLY. RESULTS INVALID')     
    RETURN                                                            
6   DO  I=1,N                                                        
       X(I)=XX(I)-PX                                                     
       Y(I)=YY(I)-PY
    enddo
    INOUT=-1                                                          
    DO I=1,N                                                        
       J=1+MOD(I,N)                                                      
       MX=X(I).GE.0.0                                                    
       NX=X(J).GE.0.0                                                    
       MY=Y(I).GE.0.0                                                    
       NY=Y(J).GE.0.0                                                    
       IF(.NOT.((MY.OR.NY).AND.(MX.OR.NX)).OR.(MX.AND.NX)) cycle
       IF(.NOT.(MY.AND.NY.AND.(MX.OR.NX).AND..NOT.(MX.AND.NX))) GO TO 3  
       INOUT=-INOUT                                                      
       cycle
!!$3     IF((Y(I)*X(J)-X(I)*Y(J))/(X(J)-X(I))) 2,4,5                       
!!$4     INOUT=0                                                           
!!$      RETURN                                                            
!!$5     INOUT=-INOUT                                                      
!!$2     CONTINUE                                                          

3      tmp=(Y(I)*X(J)-X(I)*Y(J))/(X(J)-X(I))
       IF(tmp<0) then
          cycle
       elseif(tmp==0) then
          goto 4
       else
          goto 5
       endif
4      INOUT=0                                                           
       RETURN                                                            
5      INOUT=-INOUT                                                      
    enddo
  END SUBROUTINE PNPOLY


  subroutine laplace_cylindrical2d(psi, x, z, nx, nz, jphi)
    !  use math, only : partial_derivatives_2d
    use constants, only : p_, mu0
    implicit none
    integer, intent(in) :: nx, nz
    real(p_), intent(in) :: psi(nx,nz),  x(nx), z(nz)
    real(p_), intent(out) :: jphi(nx,nz)
    real(p_) :: psi_x(nx,nz), psi_z(nx,nz), psi_xx(nx,nz), psi_xz(nx,nz), psi_zx(nx,nz),psi_zz(nx,nz)
    real(p_) :: dx, dz
    integer :: i, j  

    dx = x(2) - x(1)
    dz = z(2) - z(1)
    call partial_derivatives_2d(nx,nz,x,z, psi,   psi_x,  psi_z)
    call partial_derivatives_2d(nx,nz,x,z, psi_x, psi_xx, psi_xz)
    call partial_derivatives_2d(nx,nz,x,z, psi_z, psi_zx, psi_zz)

    do i= 1, nx
       do j=1,nz
          jphi(i,j) = psi_zz(i,j) + psi_xx(i,j)  - 1/x(i)*psi_x(i,j)
          jphi(i,j) = -jphi(i,j)/(mu0*x(i)) !to toroidal current density
       enddo
    enddo

  end subroutine laplace_cylindrical2d

  subroutine partial_derivatives_2d(nx,nz,rarray,zarray,b,b_x,b_z)
    use constants,only:p_
    implicit none
    integer,intent(in):: nx,nz
    real(p_),intent(in):: rarray(nx),zarray(nz),b(nx,nz)
    real(p_),intent(out):: b_x(nx,nz),b_z(nx,nz)
    integer:: i,j,i1,j1,i2,j2

    do i=1,nx
       do j=1,nz
          i2=i+1
          i1=i-1
          j2=j+1
          j1=j-1
          if(i.eq.1) i1=i
          if(j.eq.1) j1=j
          if(i.eq.nx) i2=i
          if(j.eq.nz) j2=j
          b_x(i,j)=(b(i2,j)-b(i1,j))/(rarray(i2)-rarray(i1))
          b_z(i,j)=(b(i,j2)-b(i,j1))/(zarray(j2)-zarray(j1))
       enddo
    end do
  end subroutine partial_derivatives_2d


  subroutine arrange_lcfs(x_lcfs, z_lcfs, np, x_axis, z_axis)
    !arrange the arrays x_lcfs_new and z_lcfs_new so that the starting point (x_lcfs_new(1),z_lcfs_new(1)) is on the high-field-side of the midplane
    use constants,only:p_
    use domain_decomposition, only : myid
    implicit none
    integer, intent(in) :: np
    real(p_), intent(inout) :: x_lcfs(np), z_lcfs(np)
    real(p_), intent(in) :: x_axis, z_axis
    real(p_) :: x_lcfs_new(np), z_lcfs_new(np), dz(np)
    real(p_) :: Rout
    real(p_) :: r_major, r_minor, eps, direction
    integer :: kk(1), k, i

    !kk=minloc(x_lcfs) ! to determine the high-field side of the midplane
    !k=kk(1)
    dz = abs((z_lcfs - z_axis))
    do i = 1, np
       if (x_lcfs(i) > x_axis) dz(i) = 10d20 ! Filtering to exclude lfs
    enddo
    kk = minloc(dz)
    k = kk(1)

    !call major_radius_on_midplane(np,x_lcfs,z_lcfs,x_axis,z_axis,Rout)
    ! write(*,*) 'inverse aspect ratio of LCFS is (definied at low-field side) ', (Rout-x_axis)/x_axis
    !  write(*,*) 'r_axis=',x_axis, 'r_major=', r_major, 'r_minor=',r_minor
    !  eps= r_minor/r_major !standard definition
    ! write(*,*) 'inverse aspect ratio of LCFS (i.e., r_minor/r_major) is ', eps
    ! write(*,*) 'ellipticity (elongation) of LCFS is ', (maxval(z_lcfs)-minval(z_lcfs))/2._p_/r_minor
    !write(*,*) 'upper triangularity of LCFS is ', (r_major-x_lcfs(maxloc(z_lcfs)))/r_minor, &
    !          & 'lower triangularity of LCFS is ', (r_major-x_lcfs(minloc(z_lcfs)))/r_minor

    !replace one point of LCFS with the new point
    !x_lcfs(k)=Rout
    !z_lcfs(k)=z_axis

    !arrange the arrays so that (x_lcfs_new(1), z_lcfs_new(1)) corresponds to (x_lcfs(k), z_lcfs(k))
    do i = 1, np
       if(k+i-1.le.np) then
          x_lcfs_new(i)=x_lcfs(k+i-1)
          z_lcfs_new(i)=z_lcfs(k+i-1)
       else
          x_lcfs_new(i)=x_lcfs(k+i-np)
          z_lcfs_new(i)=z_lcfs(k+i-np)
       endif
    enddo

    !use x_lcfs and z_lcfs to store the new data
    x_lcfs = x_lcfs_new
    z_lcfs = z_lcfs_new

    !check wheter the direction of the sequecne (r(i),z(i)) with i increasing is clockwise or anticlockwise
    !when viewed along grad_phi direction, if clockwise, switch it to anticlockwise
    !This is achieved by using the determination of the direction matrix (a well known method in graphic theory).
    !Because the contours of Psi considered here are always convex (rather than concave) polygons,
    !we can select any vertex on the curve to calculate the direction matrix. (refer to wikipedia about the direction matrix)
    direction=(x_lcfs(2)-x_lcfs(1))*(z_lcfs(3)-z_lcfs(1))-(x_lcfs(3)-x_lcfs(1))*(z_lcfs(2)-z_lcfs(1))
    if(direction .lt. 0.) then
       if(myid.eq.0) write(*,*) 'the direction of sequency (x_lcfs(i,j),z_lcfs(i,j)) &
            & with i increasing is clockwise, switch it to anticlockwise'

       do i=1,np !switch it to anticlockwise
          x_lcfs(i)=x_lcfs_new(np+1-i)
          z_lcfs(i)=z_lcfs_new(np+1-i)
       enddo
    else if (direction .gt. 0.) then
       if(myid.eq.0) write(*,*) 'the direction of sequency (x_lcfs(i,j),z_lcfs(i,j)) with i increasing is anticlockwise'
    else
       stop 'the three vertex (points) used in calculating the direction matrix is collinear'
    endif

  end subroutine arrange_lcfs



  subroutine major_radius_on_midplane(mpol,rs,zs,r_axis,z_axis,Rout)
    !given a flux surface, this subroutine determines the major radius of the point on the low/high-field side of the middle plane
    use constants,only:p_
    use interpolate_module,only: linear_1d_interpolate_nonuniform

    implicit none
    integer,intent(in):: mpol
    real(p_),intent(in):: rs(mpol), zs(mpol),r_axis,z_axis
    real(p_),intent(out):: Rout !the major radius of the point on the low/high-field-side of the mid-plane
    integer:: i,j,k1,k2,n
    real(p_):: r_select(mpol),z_select(mpol)
    !real(p_),dimension(:),allocatable:: x,z,tmp_y2
    real(p_):: tmp

    n=1
    do i=1,mpol-1 
       !if(rs(i).gt.r_axis) then !select the low-field side (i.e., the part with r larger than r_axis) of a flux surface
       if(rs(i).lt.r_axis) then !select the high-field side (i.e., the part with r less than r_axis) of a flux surface
          r_select(n)=rs(i)
          z_select(n)=zs(i)
          n=n+1
       endif
    enddo
    !  write(*,*) 'n-1= ', n-1
    !order the array according to the value of z_select
    do i=1,n-1
       do j=i+1,n-1
          if(z_select(j).le.z_select(i)) then
             !exchange the z value 
             tmp=z_select(i)
             z_select(i)=z_select(j)
             z_select(j)=tmp
             !also exchange the r value (I forgot this step in the older version, which cause a serious error)
             tmp=r_select(i)
             r_select(i)=r_select(j)
             r_select(j)=tmp
          endif
       enddo
    end do

    call linear_1d_interpolate_nonuniform(n-1,z_select,r_select,z_axis,Rout)  

  end subroutine major_radius_on_midplane


  subroutine solver_toroidal_mode_number_parallel(matrix, IPIV, source_dft, potential_dft)
    use constants, only : p_
    use control_parameters, only : nh_min, nh_max
    use domain_decomposition, only : TCLR, ntube, grid_comm
    use mpi
    implicit none
    complex(p_), intent(in) :: matrix(:,:,0:) !LU factorization of the radial coefficient matrix
    integer, intent(in) :: ipiv(:,0:) 
    complex(p_), intent(in) :: source_dft(0:,:)
    complex(p_), intent(inout) :: potential_dft(0:,:)
    logical, save :: is_first=.true.
    integer, save :: my_kn_start, my_kn_end, sendcount, n, nht
    integer, save, allocatable :: recvcounts(:), displace(:)
    complex(p_), allocatable  :: my_field(:,:), field(:,:)
    integer :: i, ierr, kn, ntask

    if (is_first.eqv..true.) then ! Needs to be genreated only for the first time and used multiple times
       is_first=.false.
       allocate(recvcounts(0:ntube-1))
       allocate(displace(0:ntube-1))
       n=size(source_dft,2) !radial grid number
       nht = nh_max - nh_min + 1 !total number of toroidal harmonics
       if(nht <= ntube) then
          my_kn_start = TCLR + nh_min
          my_kn_end = my_kn_start
          if(TCLR>nht-1) then
             my_kn_start = 0
             my_kn_end = -1
          endif
          recvcounts(0:nht-1)=1*n
          recvcounts(nht:)= 0
          do i=0,nht-1
             displace(i)=i*1*n
          enddo
       else
          ntask = nht/ntube
          my_kn_start = TCLR*ntask + nh_min
          my_kn_end = my_kn_start + ntask-1
          if(TCLR .eq. (ntube-1)) my_kn_end = nh_max !the last process handles all the remainder part
          recvcounts(:)=ntask*n
          recvcounts(ntube-1)= (nht-ntask*(ntube-1))*n  !last process contains additional elements
          do i=0,ntube-1
             displace(i)=i*ntask*n
          enddo
       endif
       sendcount= (my_kn_end - my_kn_start +1)*n
    endif

    allocate(my_field(n, my_kn_start:my_kn_end))
    allocate(field(n, nh_min:nh_max))

    do kn = my_kn_start, my_kn_end !for non-negative toroidal mode number
       call ZGETRS_wrapper(kn, matrix, IPIV, source_dft(kn,:), my_field(:,kn)) 
    enddo

    call MPI_Allgatherv(my_field, sendcount, MPI_Double_Complex, &
         &      field, recvcounts, displace, MPI_Double_Complex, Grid_comm, ierr)

    do kn = nh_min, nh_max !re-arange the gathered data
       potential_dft(kn,:) = field(:,kn)
    enddo

  end subroutine solver_toroidal_mode_number_parallel
  
end module math





