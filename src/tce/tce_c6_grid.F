c
c     Quadrature for the Casimir-Polder integral
c
c         C6 = 3/pi  Int_0^oo  alpha_A(i w) alpha_B(i w) dw
c
c     igrid = 1 : Gauss-Legendre, w = w0 (1+t)/(1-t), t in (-1,1)
c                 (weights w0 * 2/(1-t)**2 * Gauss-Legendre weight);
c                 n = 16, w0 = 0.2 is the grid of the DALTON C6 module
c     igrid = 2 : Gauss-Chebyshev as in DALTON (default), w = cot(theta),
c                 theta_i = (2i-1) pi / (4n), weight (pi/2n) (1+w**2)
c
c     The n points are returned in ascending order of w.
c
      subroutine tce_c6_grid(igrid,n,w0,w,wt)
      implicit none
#include "errquit.fh"
      integer igrid,n
      double precision w0
      double precision w(n),wt(n)
      double precision pi
      parameter (pi=3.14159265358979323846264338327950288419d0)
      integer i,j,iter
      double precision z,z1,p1,p2,p3,pp,t,theta
c
      if (n.lt.1) call errquit('tce_c6_grid: n < 1',n,INPUT_ERR)
      if (igrid.eq.1) then
c       Gauss-Legendre nodes by Newton iteration on P_n
        do i = 1, n
          z = dcos(pi*(i-0.25d0)/(n+0.5d0))
          do iter = 1, 100
            p1 = 1.0d0
            p2 = 0.0d0
            do j = 1, n
              p3 = p2
              p2 = p1
              p1 = ((2.0d0*j-1.0d0)*z*p2-(j-1.0d0)*p3)/j
            enddo
            pp = n*(z*p1-p2)/(z*z-1.0d0)
            z1 = z
            z = z1 - p1/pp
            if (dabs(z-z1).lt.1.0d-15) goto 10
          enddo
   10     continue
          pp = n*(z*p1-p2)/(z*z-1.0d0)
c         z descends from +1: store the n-i+1 element so w ascends
          t = -z
          j = i
          w(j)  = w0*(1.0d0+t)/(1.0d0-t)
          wt(j) = w0*2.0d0/((1.0d0-t)**2)*2.0d0/((1.0d0-z*z)*pp*pp)
        enddo
      elseif (igrid.eq.2) then
        do i = 1, n
          theta = (2.0d0*i-1.0d0)*pi/(4.0d0*n)
          j = n-i+1
          w(j)  = 1.0d0/dtan(theta)
          wt(j) = (pi/(2.0d0*n))/(dsin(theta)**2)
        enddo
      else
        call errquit('tce_c6_grid: unknown grid',igrid,INPUT_ERR)
      endif
      return
      end
