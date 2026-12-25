#if defined(CCSDT)
      subroutine cc3_jactest(d_f1,d_v2,d_t1,d_t2,d_t3,
     1           k_f1_offset,k_v2_offset,k_t1_offset,k_t2_offset,
     2           k_t3_offset,size_t1,size_t2,size_t3)
c
c     $Id$
c
c     Consistency test of the CCSDT/CC3 Jacobian code: the product of
c     the Jacobian (eomccsdt_x1/x2/x3) with the ground-state amplitudes,
c     J*T, must equal the central difference
c         [ Omega(T+d*T) - Omega(T-d*T) ] / (2 d)
c     of the amplitude residuals (ccsdt_t1/t2/t3), for every row.
c     Switched on with  set tce:cc3jactest T  .
c
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
      integer d_f1,d_v2,d_t1,d_t2,d_t3
      integer k_f1_offset,k_v2_offset
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer size_t1,size_t2,size_t3
      integer p1,p2,p3,m1,m2,m3,j1,j2,j3
      double precision delta
      double precision a1,a2,a3,n1,n2,n3
      character*255 filename
      logical nodezero
      nodezero=(ga_nodeid().eq.0)
      delta=1.0d-4
c
      call tce_filename('jt_p1',filename)
      call createfile(filename,p1,size_t1)
      call tce_filename('jt_p2',filename)
      call createfile(filename,p2,size_t2)
      call tce_filename('jt_p3',filename)
      call createfile(filename,p3,size_t3)
      call tce_filename('jt_m1',filename)
      call createfile(filename,m1,size_t1)
      call tce_filename('jt_m2',filename)
      call createfile(filename,m2,size_t2)
      call tce_filename('jt_m3',filename)
      call createfile(filename,m3,size_t3)
c     amplitudes T(1+d) -> (p1,p2,p3);  T(1-d) -> (m1,m2,m3)
      call tce_zero(p1,size_t1)
      call tce_zero(p2,size_t2)
      call tce_zero(p3,size_t3)
      call tce_zero(m1,size_t1)
      call tce_zero(m2,size_t2)
      call tce_zero(m3,size_t3)
      call daxpyfile(1,1.0d0+delta,d_t1,p1,size_t1)
      call daxpyfile(1,1.0d0+delta,d_t2,p2,size_t2)
      call daxpyfile(1,1.0d0+delta,d_t3,p3,size_t3)
      call daxpyfile(1,1.0d0-delta,d_t1,m1,size_t1)
      call daxpyfile(1,1.0d0-delta,d_t2,m2,size_t2)
      call daxpyfile(1,1.0d0-delta,d_t3,m3,size_t3)
c     residuals at the displaced points (r+ in j*, r- in a temp)
      call tce_filename('jt_rp1',filename)
      call createfile(filename,j1,size_t1)
      call ccsdt_t1(d_f1,j1,p1,p2,p3,d_v2,
     1     k_f1_offset,k_t1_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset)
      call reconcilefile(j1,size_t1)
      call tce_filename('jt_rp2',filename)
      call createfile(filename,j2,size_t2)
      call ccsdt_t2(d_f1,j2,p1,p2,p3,d_v2,
     1     k_f1_offset,k_t2_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset,size_t2)
      call reconcilefile(j2,size_t2)
      call tce_filename('jt_rp3',filename)
      call createfile(filename,j3,size_t3)
      call ccsdt_t3(d_f1,j3,p1,p2,p3,d_v2,
     1     k_f1_offset,k_t3_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset)
      call reconcilefile(j3,size_t3)
c     p* := (r+ - r-)/(2 d)  : p = r+/(2d) ; subtract r-/(2d)
      call tce_zero(p1,size_t1)
      call tce_zero(p2,size_t2)
      call tce_zero(p3,size_t3)
      call daxpyfile(1,1.0d0/(2.0d0*delta),j1,p1,size_t1)
      call daxpyfile(1,1.0d0/(2.0d0*delta),j2,p2,size_t2)
      call daxpyfile(1,1.0d0/(2.0d0*delta),j3,p3,size_t3)
      call tce_zero(j1,size_t1)
      call tce_zero(j2,size_t2)
      call tce_zero(j3,size_t3)
      call ccsdt_t1(d_f1,j1,m1,m2,m3,d_v2,
     1     k_f1_offset,k_t1_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset)
      call reconcilefile(j1,size_t1)
      call ccsdt_t2(d_f1,j2,m1,m2,m3,d_v2,
     1     k_f1_offset,k_t2_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset,size_t2)
      call reconcilefile(j2,size_t2)
      call ccsdt_t3(d_f1,j3,m1,m2,m3,d_v2,
     1     k_f1_offset,k_t3_offset,k_t1_offset,
     2     k_t2_offset,k_t3_offset,k_v2_offset)
      call reconcilefile(j3,size_t3)
      call daxpyfile(1,-1.0d0/(2.0d0*delta),j1,p1,size_t1)
      call daxpyfile(1,-1.0d0/(2.0d0*delta),j2,p2,size_t2)
      call daxpyfile(1,-1.0d0/(2.0d0*delta),j3,p3,size_t3)
c     m* := J*T
      call tce_zero(m1,size_t1)
      call tce_zero(m2,size_t2)
      call tce_zero(m3,size_t3)
      call eomccsdt_x1(d_f1,m1,d_t1,d_t2,d_v2,
     1     d_t1,d_t2,d_t3,k_f1_offset,k_t1_offset,
     2     k_t1_offset,k_t2_offset,k_v2_offset,
     3     k_t1_offset,k_t2_offset,k_t3_offset)
      call eomccsdt_x2(d_f1,m2,d_t1,d_t2,d_t3,d_v2,
     1     d_t1,d_t2,d_t3,k_f1_offset,k_t2_offset,
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     3     k_t1_offset,k_t2_offset,k_t3_offset)
      call eomccsdt_x3(d_f1,m3,d_t1,d_t2,d_t3,d_v2,
     1     d_t1,d_t2,d_t3,k_f1_offset,k_t3_offset,
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     3     k_t1_offset,k_t2_offset,k_t3_offset)
      call reconcilefile(m1,size_t1)
      call reconcilefile(m2,size_t2)
      call reconcilefile(m3,size_t3)
c     norms of J*T and of (J*T - fd)
      call tce_residual_t1(m1,k_t1_offset,n1)
      call tce_residual_t2(m2,k_t2_offset,n2)
      call tce_residual_t3(m3,k_t3_offset,n3)
      call daxpyfile(1,-1.0d0,p1,m1,size_t1)
      call daxpyfile(1,-1.0d0,p2,m2,size_t2)
      call daxpyfile(1,-1.0d0,p3,m3,size_t3)
      call tce_residual_t1(m1,k_t1_offset,a1)
      call tce_residual_t2(m2,k_t2_offset,a2)
      call tce_residual_t3(m3,k_t3_offset,a3)
      if (nodezero) then
        write(LuOut,9000) delta
        write(LuOut,9010) 1,n1,a1
        write(LuOut,9010) 2,n2,a2
        write(LuOut,9010) 3,n3,a3
        call util_flush(LuOut)
      endif
 9000 format(/,1x,'Jacobian consistency test: J*T vs finite difference',
     1 ' of the residuals, delta = ',1pe9.2,/,
     2 1x,'row      |J*T|          |J*T - FD|')
 9010 format(1x,i3,2(1x,1pe15.6))
      call deletefile(j3)
      call deletefile(j2)
      call deletefile(j1)
      call deletefile(m3)
      call deletefile(m2)
      call deletefile(m1)
      call deletefile(p3)
      call deletefile(p2)
      call deletefile(p1)
      return
      end
#endif
