c
c     Solver helpers for the coupled real/imaginary linear response
c     equation (A - i*omega) T = -xi (see tce_jacobi_cx.F).
c
c     The amplitude vector is (Tr1,Tr2,Tr3,Ti1,Ti2,Ti3) = sets 1..6.
c     Every call performs a Jacobi step and a DIIS extrapolation over
c     the last nh (Jacobi-updated amplitude, residual) pairs.
c
      subroutine tce_diis_cx_init()
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "errquit.fh"
#include "tce_diis_cx.fh"
      integer s,p
      do s = 1, 12
        do p = 1, cxmax
          if ((cxmagic.eq.123456).and.cxexist(s,p))
     1      call deletefile(cxfile(s,p))
          cxexist(s,p) = .false.
        enddo
      enddo
      cxmagic = 123456
      cxptr = 0
      cxnum = 0
      return
      end
c
c
      subroutine tce_diis_cx(nh,omega,
     1           d_r1,d_r2,d_r3,d_i1,d_i2,d_i3,
     2           d_t1,d_t2,d_t3,d_u1,d_u2,d_u3,
     3           k_t1_offset,k_t2_offset,k_t3_offset,
     4           size_t1,size_t2,size_t3)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "stdio.fh"
#include "util.fh"
#include "sf.fh"
#include "errquit.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_diis_cx.fh"
      integer nh
      double precision omega
      integer d_r1,d_r2,d_r3,d_i1,d_i2,d_i3
      integer d_t1,d_t2,d_t3,d_u1,d_u2,d_u3
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer size_t1,size_t2,size_t3
      integer dr(6),dx(6),sz(6)
      integer s,p,i,j,info,nu
      double precision a(cxmax+1,cxmax+1),b(cxmax+1)
      integer iwork(cxmax+1)
      integer hx(cxmax)
      double precision ddotfile
      external ddotfile
      character*255 filename
      logical nodezero
c
      nodezero = (ga_nodeid().eq.0)
      if (nh.gt.cxmax) call errquit('tce_diis_cx: nh too large',nh,
     1  INPUT_ERR)
      dr(1)=d_r1
      dr(2)=d_r2
      dr(3)=d_r3
      dr(4)=d_i1
      dr(5)=d_i2
      dr(6)=d_i3
      dx(1)=d_t1
      dx(2)=d_t2
      dx(3)=d_t3
      dx(4)=d_u1
      dx(5)=d_u2
      dx(6)=d_u3
      sz(1)=size_t1
      sz(2)=size_t2
      sz(3)=size_t3
      sz(4)=size_t1
      sz(5)=size_t2
      sz(6)=size_t3
c
c     Jacobi step: T <- T + dT
c
      call tce_jacobi_cx1(d_r1,d_i1,d_t1,d_u1,k_t1_offset,omega,1.0d0)
      call tce_jacobi_cx2(d_r2,d_i2,d_t2,d_u2,k_t2_offset,omega,1.0d0)
      call tce_jacobi_cx3(d_r3,d_i3,d_t3,d_u3,k_t3_offset,omega,1.0d0)
c
c     store (T,R) in the round robin history
c
      cxptr = cxptr + 1
      if (cxptr.gt.nh) cxptr = 1
      if (cxnum.lt.nh) cxnum = cxnum + 1
      nu = cxnum
      do s = 1, 6
        do j = 0, 1
          if (.not.cxexist(s+6*j,cxptr)) then
            call tce_filenameindexed((s+6*j-1)*cxmax+cxptr,'cxh',
     1        filename)
            call createfile(filename,cxfile(s+6*j,cxptr),sz(s))
            call gatoeaf(cxfile(s+6*j,cxptr))
            call gatodra(cxfile(s+6*j,cxptr))
            cxexist(s+6*j,cxptr) = .true.
          endif
        enddo
        call copyfile(dx(s),cxfile(s,cxptr),sz(s))
        call copyfile(dr(s),cxfile(s+6,cxptr),sz(s))
      enddo
      if (nu.lt.2) return
c
c     DIIS: minimize |sum c_i R_i| with sum c_i = 1
c
      do i = 1, nu
        do j = i, nu
          a(i,j) = 0.0d0
          do s = 1, 6
            a(i,j) = a(i,j) + ddotfile(cxfile(s+6,i),cxfile(s+6,j),
     1                                 sz(s))
          enddo
          a(j,i) = a(i,j)
        enddo
      enddo
      do i = 1, nu
        a(i,nu+1) = -1.0d0
        a(nu+1,i) = -1.0d0
        b(i) = 0.0d0
      enddo
      a(nu+1,nu+1) = 0.0d0
      b(nu+1) = -1.0d0
      call dgesv(nu+1,1,a,cxmax+1,iwork,b,cxmax+1,info)
      if (info.ne.0) then
c       singular: fall back to the plain Jacobi step
        if (nodezero) write(LuOut,*) 'tce_diis_cx: DIIS skipped'
        return
      endif
      do s = 1, 6
        do i = 1, nu
          hx(i) = cxfile(s,i)
        enddo
        call daxfile(nu,b,hx,dx(s),sz(s))
      enddo
      call ga_sync()
      return
      end
