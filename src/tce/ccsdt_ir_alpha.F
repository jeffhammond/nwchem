c
c     CCSDT dipole polarizability at imaginary frequencies,
c     alpha(i*omega).  See ccsd_ir_alpha.F for the method: the response
c     equation (A - i*omega) T = -xi is solved through the real problem
c     (A*A + omega**2) Z = -xi, Re T = A Z, Im T = omega Z, with Re T
c     in the "+omega" amplitude slot of the frequency and Im T in the
c     "-omega" slot.
c
c     The CCSDT response function of the real-frequency code,
c     ccsdt_lr_alpha_offdiag(a,b,c,...), is linear in b and in a (c = a)
c     and bilinear in (a,b), so that g(a,b) = f(a,b,a) obeys
c
c       Re f[T^A(iw),T^B(-iw),T^A(iw)] =
c          g(Re A,Re B) + g(Im A,Im B) - g(0,Im B) - g(Im A,0)
c
c     and alpha_AB(i*omega) = -Re f[...].  At omega = 0 it is
c     -g(A,B) with the real-frequency solver.
c
#if defined(CCSDTLR)
      subroutine ccsdt_ir_alpha(rtdb,d_a0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     2           d_tr1,d_tr2,d_tr3,
     3           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_t3_offset,
     5           k_l1_offset,k_l2_offset,k_l3_offset,
     6           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     7           size_tr1,size_tr2,size_tr3)
      implicit none
#include "rtdb.fh"
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
#include "tce_restart.fh"
c
      integer rtdb
      integer axis,omegacount,ibase
      double precision alphak(3,3,maxnumfreq)
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3
      integer d_tr1(*),d_tr2(*),d_tr3(*)
      integer k_a0_offset
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_l1_offset,k_l2_offset,k_l3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      logical nodezero
      character*4 irrepname
      character*3 axisname(3)
      data axisname/'X','Y','Z'/
c
      nodezero=(ga_nodeid().eq.0)
c
      do omegacount=1,anumfreq
        omega = afreq(omegacount)
        ibase = 6*(omegacount-1)
        do axis = 1, 3
          if (respaxis(axis)) then
            irrep_d=sym_abelian_axis(geom,axis)
            call sym_irrepname(geom,irrep_d+1,irrepname)
            if (nodezero.and.util_print('mod1',print_default)) then
              write(LuOut,*)
              write(LuOut,9440) axisname(axis),irrepname
            endif
            irrep_o=irrep_d
            irrep_x=irrep_d
            if (nodezero) write(LuOut,9431) omega
            call ccsdt_ir_iter(axis,ibase,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,d_tr1,d_tr2,d_tr3,
     2           k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_t3_offset,
     4           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     5           size_tr1,size_tr2,size_tr3)
          endif ! respaxis(axis)
        enddo ! axis loop
c
        call ccsdt_ir_alpha_eval(rtdb,omega,ibase,
     1       d_a0,d_f1,d_v2,d_d1,
     2       d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     3       d_tr1,d_tr2,d_tr3,
     4       k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5       k_t1_offset,k_t2_offset,k_t3_offset,
     6       k_l1_offset,k_l2_offset,k_l3_offset,
     7       k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8       size_tr1,size_tr2,size_tr3,alphak(1,1,omegacount))
      enddo ! omegacount loop
c
      if (c6resp) call ccsd_ir_c6(alphak,'CCSDT')
c
 9431 format(/,1x,'Imaginary frequency = ',f15.7,' i / au')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
      return
      end
c
c
c     Solve (A*A + omega**2) Z = -xi for one axis (omega > 0), or
c     A T = -xi for omega = 0.  On exit slot ibase holds Re T and slot
c     ibase+3 holds Im T (zero at omega = 0).
c
      subroutine ccsdt_ir_iter(axis,ibase,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,d_tr1,d_tr2,d_tr3,
     2           k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_t3_offset,
     4           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     5           size_tr1,size_tr2,size_tr3)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
#include "tce_restart.fh"
c
      integer axis,ibase,iter,dummy
      integer rslot,zslot
      integer d_f1,d_v2,d_d1(3),d_t1,d_t2,d_t3
      integer d_tr1(*),d_tr2(*),d_tr3(*)
      integer d_rr1(3),d_rr2(3),d_rr3(3)
      integer d_ri1(3),d_ri2(3),d_ri3(3)
      integer cxdiis
      parameter (cxdiis=8)
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      double precision omega
      double precision cpu,wall
      double precision residual,rr1,rr2,rr3,ri1,ri2,ri3
      character*255 filename
      character*5 rr1filename(3)
      data rr1filename/'rr1x ','rr1y ','rr1z '/
      character*5 rr2filename(3)
      data rr2filename/'rr2x ','rr2y ','rr2z '/
      character*5 rr3filename(3)
      data rr3filename/'rr3x ','rr3y ','rr3z '/
      character*5 ri1filename(3)
      data ri1filename/'ri1x ','ri1y ','ri1z '/
      character*5 ri2filename(3)
      data ri2filename/'ri2x ','ri2y ','ri2z '/
      character*5 ri3filename(3)
      data ri3filename/'ri3x ','ri3y ','ri3z '/
      logical nodezero
c
      nodezero=(ga_nodeid().eq.0)
      rslot = ibase
      zslot = ibase + 3
c
      if (omega.eq.0.0d0) then
c
c       static limit: A T = -xi, real
c
        call tce_zero(d_tr1(axis+rslot),size_tr1(axis))
        call tce_zero(d_tr2(axis+rslot),size_tr2(axis))
        call tce_zero(d_tr3(axis+rslot),size_tr3(axis))
        call tce_zero(d_tr1(axis+zslot),size_tr1(axis))
        call tce_zero(d_tr2(axis+zslot),size_tr2(axis))
        call tce_zero(d_tr3(axis+zslot),size_tr3(axis))
        call tce_diis_init()
        do iter=1,maxiter
          cpu=-util_cpusec()
          wall=-util_wallsec()
          if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSDT-IR"
          call ccsdt_ir_resid(axis,0.0d0,
     1         d_rr1,d_rr2,d_rr3,rr1filename,rr2filename,rr3filename,
     2         d_tr1(axis+rslot),d_tr2(axis+rslot),d_tr3(axis+rslot),
     3         d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,
     4         k_f1_offset,k_v2_offset,k_d1_offset,
     5         k_t1_offset,k_t2_offset,k_t3_offset,
     6         k_tr1_offset,k_tr2_offset,k_tr3_offset,
     7         size_tr1,size_tr2,size_tr3,.true.,
     8         d_tr1(axis+rslot),d_tr2(axis+rslot),d_tr3(axis+rslot))
          call tce_residual_tr1(d_rr1(axis),k_tr1_offset(axis),rr1)
          call tce_residual_tr2(d_rr2(axis),k_tr2_offset(axis),rr2)
          call tce_residual_tr3(d_rr3(axis),k_tr3_offset(axis),rr3)
          residual = max(rr1,rr2,rr3)
          cpu=cpu+util_cpusec()
          wall=wall+util_wallsec()
          if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
          if (residual .lt. thresh) then
            if (nodezero) write(LuOut,9410)
            call deletefile(d_rr3(axis))
            call deletefile(d_rr2(axis))
            call deletefile(d_rr1(axis))
            call tce_diis_tidy()
            return
          endif
          call tce_diis2(.false.,iter,.true.,.true.,.true.,.false.,
     1         d_rr1(axis),d_tr1(axis+rslot),k_tr1_offset(axis),
     2         size_tr1(axis),
     3         d_rr2(axis),d_tr2(axis+rslot),k_tr2_offset(axis),
     4         size_tr2(axis),
     5         d_rr3(axis),d_tr3(axis+rslot),k_tr3_offset(axis),
     6         size_tr3(axis),
     7         dummy,dummy,dummy,dummy,0.0d0)
          call deletefile(d_rr3(axis))
          call deletefile(d_rr2(axis))
          call deletefile(d_rr1(axis))
          if (nodezero) call util_flush(LuOut)
        enddo
        call errquit('ccsdt_ir_iter: maxiter exceeded',iter,CALC_ERR)
      endif
c
c     omega > 0: coupled real/imaginary system
c
c       Rr = A Tr + omega Ti + xi = 0
c       Ri = A Ti - omega Tr      = 0
c
c     with Tr in slot ibase and Ti in slot ibase+3, solved with a
c     2x2-block Jacobi preconditioner and DIIS over all six amplitude
c     sets (tce_diis_cx).
c
      call tce_zero(d_tr1(axis+rslot),size_tr1(axis))
      call tce_zero(d_tr2(axis+rslot),size_tr2(axis))
      call tce_zero(d_tr3(axis+rslot),size_tr3(axis))
      call tce_zero(d_tr1(axis+zslot),size_tr1(axis))
      call tce_zero(d_tr2(axis+zslot),size_tr2(axis))
      call tce_zero(d_tr3(axis+zslot),size_tr3(axis))
      call tce_diis_cx_init()
      do iter=1,maxiter
        cpu=-util_cpusec()
        wall=-util_wallsec()
        if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSDT-IR"
c
c       Rr = A Tr + omega Ti + xi
c
        call tce_filename(rr1filename(axis),filename)
        call createfile(filename,d_rr1(axis),size_tr1(axis))
        call tce_zero(d_rr1(axis),size_tr1(axis))
        call tce_filename(rr2filename(axis),filename)
        call createfile(filename,d_rr2(axis),size_tr2(axis))
        call tce_zero(d_rr2(axis),size_tr2(axis))
        call tce_filename(rr3filename(axis),filename)
        call createfile(filename,d_rr3(axis),size_tr3(axis))
        call tce_zero(d_rr3(axis),size_tr3(axis))
        call daxpyfile(1,omega,d_tr1(axis+zslot),d_rr1(axis),
     1       size_tr1(axis))
        call daxpyfile(1,omega,d_tr2(axis+zslot),d_rr2(axis),
     1       size_tr2(axis))
        call daxpyfile(1,omega,d_tr3(axis+zslot),d_rr3(axis),
     1       size_tr3(axis))
        call ccsdt_ir_applya(axis,d_rr1(axis),d_rr2(axis),d_rr3(axis),
     1       d_tr1(axis+rslot),d_tr2(axis+rslot),d_tr3(axis+rslot),
     2       d_f1,d_v2,d_t1,d_t2,d_t3,
     3       k_f1_offset,k_v2_offset,
     4       k_t1_offset,k_t2_offset,k_t3_offset,
     5       k_tr1_offset,k_tr2_offset,k_tr3_offset)
        call ccsdt_o1(d_rr1(axis),d_d1(axis),d_t1,d_t2,
     1       k_tr1_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset)
        call ccsdt_o2(d_rr2(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1       k_tr2_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset,k_t3_offset)
        call ccsdt_o3(d_rr3(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1       k_tr3_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset,k_t3_offset)
        call reconcilefile(d_rr1(axis),size_tr1(axis))
        call reconcilefile(d_rr2(axis),size_tr2(axis))
        call reconcilefile(d_rr3(axis),size_tr3(axis))
        call tce_residual_tr1(d_rr1(axis),k_tr1_offset(axis),rr1)
        call tce_residual_tr2(d_rr2(axis),k_tr2_offset(axis),rr2)
        call tce_residual_tr3(d_rr3(axis),k_tr3_offset(axis),rr3)
c
c       Ri = A Ti - omega Tr
c
        call tce_filename(ri1filename(axis),filename)
        call createfile(filename,d_ri1(axis),size_tr1(axis))
        call tce_zero(d_ri1(axis),size_tr1(axis))
        call tce_filename(ri2filename(axis),filename)
        call createfile(filename,d_ri2(axis),size_tr2(axis))
        call tce_zero(d_ri2(axis),size_tr2(axis))
        call tce_filename(ri3filename(axis),filename)
        call createfile(filename,d_ri3(axis),size_tr3(axis))
        call tce_zero(d_ri3(axis),size_tr3(axis))
        call daxpyfile(1,-omega,d_tr1(axis+rslot),d_ri1(axis),
     1       size_tr1(axis))
        call daxpyfile(1,-omega,d_tr2(axis+rslot),d_ri2(axis),
     1       size_tr2(axis))
        call daxpyfile(1,-omega,d_tr3(axis+rslot),d_ri3(axis),
     1       size_tr3(axis))
        call ccsdt_ir_applya(axis,d_ri1(axis),d_ri2(axis),d_ri3(axis),
     1       d_tr1(axis+zslot),d_tr2(axis+zslot),d_tr3(axis+zslot),
     2       d_f1,d_v2,d_t1,d_t2,d_t3,
     3       k_f1_offset,k_v2_offset,
     4       k_t1_offset,k_t2_offset,k_t3_offset,
     5       k_tr1_offset,k_tr2_offset,k_tr3_offset)
        call reconcilefile(d_ri1(axis),size_tr1(axis))
        call reconcilefile(d_ri2(axis),size_tr2(axis))
        call reconcilefile(d_ri3(axis),size_tr3(axis))
        call tce_residual_tr1(d_ri1(axis),k_tr1_offset(axis),ri1)
        call tce_residual_tr2(d_ri2(axis),k_tr2_offset(axis),ri2)
        call tce_residual_tr3(d_ri3(axis),k_tr3_offset(axis),ri3)
c
        residual = max(rr1,rr2,rr3,ri1,ri2,ri3)
        cpu=cpu+util_cpusec()
        wall=wall+util_wallsec()
        if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
        if (residual .lt. thresh) then
          if (nodezero) write(LuOut,9410)
          call deletefile(d_ri3(axis))
          call deletefile(d_ri2(axis))
          call deletefile(d_ri1(axis))
          call deletefile(d_rr3(axis))
          call deletefile(d_rr2(axis))
          call deletefile(d_rr1(axis))
          call tce_diis_cx_init()
          return
        endif
        call tce_diis_cx(cxdiis,omega,
     1       d_rr1(axis),d_rr2(axis),d_rr3(axis),
     2       d_ri1(axis),d_ri2(axis),d_ri3(axis),
     3       d_tr1(axis+rslot),d_tr2(axis+rslot),d_tr3(axis+rslot),
     4       d_tr1(axis+zslot),d_tr2(axis+zslot),d_tr3(axis+zslot),
     5       k_tr1_offset(axis),k_tr2_offset(axis),k_tr3_offset(axis),
     6       size_tr1(axis),size_tr2(axis),size_tr3(axis))
        call deletefile(d_ri3(axis))
        call deletefile(d_ri2(axis))
        call deletefile(d_ri1(axis))
        call deletefile(d_rr3(axis))
        call deletefile(d_rr2(axis))
        call deletefile(d_rr1(axis))
        if (nodezero) call util_flush(LuOut)
      enddo ! iter loop
      call errquit('ccsdt_ir_iter: maxiter exceeded',iter,CALC_ERR)
c
 9400 format(/,1x,A,' iterations',/,
     1  1x,'---------------------------------------------',/
     2  1x,'Iter          Residuum            Cpu    Wall',/
     3  1x,'---------------------------------------------')
 9410 format(
     1  1x,'---------------------------------------------',/
     2  1x,'Iterations converged')
 9420 format(1x,i4,f25.13,2f8.1)
      return
      end
c
c
c     rr += A v  (the CCSDT Jacobian applied to the amplitudes v,
c     with t as the CCSDT ground-state amplitudes).
c
      subroutine ccsdt_ir_applya(axis,rr1,rr2,rr3,v1,v2a,v3,
     1           d_f1,d_v2,d_t1,d_t2,d_t3,
     2           k_f1_offset,k_v2_offset,
     3           k_t1_offset,k_t2_offset,k_t3_offset,
     4           k_tr1_offset,k_tr2_offset,k_tr3_offset)
      implicit none
#include "tce.fh"
      integer axis
      integer rr1,rr2,rr3,v1,v2a,v3
      integer d_f1,d_v2,d_t1,d_t2,d_t3
      integer k_f1_offset,k_v2_offset
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
c
      call eomccsdt_x1(d_f1,rr1,d_t1,d_t2,d_v2,
     1     v1,v2a,v3,k_f1_offset,k_tr1_offset(axis),
     2     k_t1_offset,k_t2_offset,k_v2_offset,
     3     k_tr1_offset(axis),k_tr2_offset(axis),
     4     k_tr3_offset(axis))
      call eomccsdt_x2(d_f1,rr2,d_t1,d_t2,d_t3,d_v2,
     1     v1,v2a,v3,k_f1_offset,k_tr2_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     3     k_tr1_offset(axis),k_tr2_offset(axis),
     4     k_tr3_offset(axis))
      call eomccsdt_x3(d_f1,rr3,d_t1,d_t2,d_t3,d_v2,
     1     v1,v2a,v3,k_f1_offset,k_tr3_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     3     k_tr1_offset(axis),k_tr2_offset(axis),
     4     k_tr3_offset(axis))
      return
      end
c
c
c     Residual files d_rr*(axis) = shift * Z + xi + A v, where v is
c     the amplitude triple (v1,v2a,v3) and Z the triple (z1,z2,z3)
c     (unused when static is true).  The files are created here and
c     are returned reconciled.
c
      subroutine ccsdt_ir_resid(axis,shift,
     1           d_rr1,d_rr2,d_rr3,rr1filename,rr2filename,rr3filename,
     2           v1,v2a,v3,
     3           d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,
     4           k_f1_offset,k_v2_offset,k_d1_offset,
     5           k_t1_offset,k_t2_offset,k_t3_offset,
     6           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     7           size_tr1,size_tr2,size_tr3,static,z1,z2,z3)
      implicit none
#include "tce.fh"
      integer axis
      double precision shift
      integer d_rr1(3),d_rr2(3),d_rr3(3)
      character*5 rr1filename(3),rr2filename(3),rr3filename(3)
      integer v1,v2a,v3,z1,z2,z3
      integer d_f1,d_v2,d_d1(3),d_t1,d_t2,d_t3
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      logical static
      character*255 filename
c
      call tce_filename(rr1filename(axis),filename)
      call createfile(filename,d_rr1(axis),size_tr1(axis))
      call tce_zero(d_rr1(axis),size_tr1(axis))
      call tce_filename(rr2filename(axis),filename)
      call createfile(filename,d_rr2(axis),size_tr2(axis))
      call tce_zero(d_rr2(axis),size_tr2(axis))
      call tce_filename(rr3filename(axis),filename)
      call createfile(filename,d_rr3(axis),size_tr3(axis))
      call tce_zero(d_rr3(axis),size_tr3(axis))
      if (.not.static) then
        call daxpyfile(1,shift,z1,d_rr1(axis),size_tr1(axis))
        call daxpyfile(1,shift,z2,d_rr2(axis),size_tr2(axis))
        call daxpyfile(1,shift,z3,d_rr3(axis),size_tr3(axis))
      endif
      call ccsdt_ir_applya(axis,d_rr1(axis),d_rr2(axis),d_rr3(axis),
     1     v1,v2a,v3,d_f1,d_v2,d_t1,d_t2,d_t3,
     2     k_f1_offset,k_v2_offset,
     3     k_t1_offset,k_t2_offset,k_t3_offset,
     4     k_tr1_offset,k_tr2_offset,k_tr3_offset)
      call ccsdt_o1(d_rr1(axis),d_d1(axis),d_t1,d_t2,
     1     k_tr1_offset(axis),k_d1_offset(axis),
     2     k_t1_offset,k_t2_offset)
      call ccsdt_o2(d_rr2(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1     k_tr2_offset(axis),k_d1_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset)
      call ccsdt_o3(d_rr3(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1     k_tr3_offset(axis),k_d1_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset)
      call reconcilefile(d_rr1(axis),size_tr1(axis))
      call reconcilefile(d_rr2(axis),size_tr2(axis))
      call reconcilefile(d_rr3(axis),size_tr3(axis))
      return
      end
c
c
c     g(a,b) = f(a,b,a): the real-frequency CCSDT response function
c     with the amplitudes of axis A (a = c) and axis B (b).
c
      subroutine ccsdt_ir_g(axisA,axisB,gval,
     1           a1,a2,a3,b1,b2,b3,d_a0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     3           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_t3_offset,
     5           k_l1_offset,k_l2_offset,k_l3_offset,
     6           k_tr1_offset,k_tr2_offset,k_tr3_offset)
      implicit none
#include "tce.fh"
      integer axisA,axisB
      double precision gval
      integer a1,a2,a3,b1,b2,b3
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3
      integer k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_l1_offset,k_l2_offset,k_l3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
c
      call ccsdt_lr_alpha_offdiag(a1,a2,a3,b1,b2,b3,a1,a2,a3,
     1     d_f1,d_a0,d_d1(axisA),d_d1(axisB),d_t1,d_t2,d_t3,
     2     d_v2,d_lambda1,d_lambda2,d_lambda3,
     3     k_tr1_offset(axisA),k_tr2_offset(axisA),
     4     k_tr3_offset(axisA),k_tr1_offset(axisB),
     5     k_tr2_offset(axisB),k_tr3_offset(axisB),
     6     k_tr1_offset(axisA),k_tr2_offset(axisA),
     7     k_tr3_offset(axisA),k_f1_offset,k_a0_offset,
     8     k_d1_offset(axisA),k_d1_offset(axisB),
     9     k_t1_offset,k_t2_offset,k_t3_offset,
     1     k_v2_offset,k_l1_offset,k_l2_offset,k_l3_offset)
      gval=0.0d0
      call reconcilefile(d_a0,1)
      call get_block(d_a0,gval,1,0)
      call tce_zero(d_a0,1)
      return
      end
c
c
c     Evaluate alpha(i*omega) from Re T (slot ibase) and Im T
c     (slot ibase+3).
c
      subroutine ccsdt_ir_alpha_eval(rtdb,omega,ibase,
     1           d_a0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     3           d_tr1,d_tr2,d_tr3,
     4           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5           k_t1_offset,k_t2_offset,k_t3_offset,
     6           k_l1_offset,k_l2_offset,k_l3_offset,
     7           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8           size_tr1,size_tr2,size_tr3,alphaout)
      implicit none
      integer rtdb
      integer ibase
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
#include "tce_cc3.fh"
c
      integer i,j,axisA,axisB,islot
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3
      integer d_tr1(*),d_tr2(*),d_tr3(*)
      integer k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_l1_offset,k_l2_offset,k_l3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      integer z_a1,z_a2,z_a3,z_b1,z_b2,z_b3
      integer irrep_g
      parameter (irrep_g=0)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      double precision cpu,wall
      double precision g,gsum
      double precision alpha(3,3)
      double precision alphaout(3,3)
      double precision alphaiso
      character*1 axisname(3)
      character*5 mname
      data axisname/'X','Y','Z'/
      character*255 filename
      logical nodezero
c
      nodezero=(ga_nodeid().eq.0)
      mname='CCSDT'
      if (cc3_on) mname='CC3'
      cpu=-util_cpusec()
      wall=-util_wallsec()
      islot = ibase + 3
c
      do axisA = 1, 3
        do axisB = 1, axisA
          alpha(axisA,axisB)=0.0d0
          if (respaxis(axisA).and.respaxis(axisB)) then
            irrep_a=sym_abelian_axis(geom,axisA)
            irrep_b=sym_abelian_axis(geom,axisB)
            irrep_y=irrep_g
            irrep_c=irrep_a
            irrep_oa=irrep_a
            irrep_ob=irrep_b
c
            call tce_filename('a0',filename)
            call createfile(filename,d_a0,1)
            call tce_zero(d_a0,1)
c
c           g(Re A, Re B)
c
            call ccsdt_ir_g(axisA,axisB,gsum,
     1           d_tr1(axisA+ibase),d_tr2(axisA+ibase),
     2           d_tr3(axisA+ibase),
     3           d_tr1(axisB+ibase),d_tr2(axisB+ibase),
     4           d_tr3(axisB+ibase),
     5           d_a0,d_f1,d_v2,d_d1,
     6           d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     7           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     8           k_t1_offset,k_t2_offset,k_t3_offset,
     9           k_l1_offset,k_l2_offset,k_l3_offset,
     1           k_tr1_offset,k_tr2_offset,k_tr3_offset)
c
            if (omega.ne.0.0d0) then
c
c             + g(Im A, Im B) - g(0, Im B) - g(Im A, 0)
c
              call tce_filename('za1',filename)
              call createfile(filename,z_a1,size_tr1(axisA))
              call tce_zero(z_a1,size_tr1(axisA))
              call tce_filename('za2',filename)
              call createfile(filename,z_a2,size_tr2(axisA))
              call tce_zero(z_a2,size_tr2(axisA))
              call tce_filename('za3',filename)
              call createfile(filename,z_a3,size_tr3(axisA))
              call tce_zero(z_a3,size_tr3(axisA))
              call tce_filename('zb1',filename)
              call createfile(filename,z_b1,size_tr1(axisB))
              call tce_zero(z_b1,size_tr1(axisB))
              call tce_filename('zb2',filename)
              call createfile(filename,z_b2,size_tr2(axisB))
              call tce_zero(z_b2,size_tr2(axisB))
              call tce_filename('zb3',filename)
              call createfile(filename,z_b3,size_tr3(axisB))
              call tce_zero(z_b3,size_tr3(axisB))
c
              call ccsdt_ir_g(axisA,axisB,g,
     1             d_tr1(axisA+islot),d_tr2(axisA+islot),
     2             d_tr3(axisA+islot),
     3             d_tr1(axisB+islot),d_tr2(axisB+islot),
     4             d_tr3(axisB+islot),
     5             d_a0,d_f1,d_v2,d_d1,
     6             d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     7             k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     8             k_t1_offset,k_t2_offset,k_t3_offset,
     9             k_l1_offset,k_l2_offset,k_l3_offset,
     1             k_tr1_offset,k_tr2_offset,k_tr3_offset)
              gsum = gsum + g
              call ccsdt_ir_g(axisA,axisB,g,
     1             z_a1,z_a2,z_a3,
     3             d_tr1(axisB+islot),d_tr2(axisB+islot),
     4             d_tr3(axisB+islot),
     5             d_a0,d_f1,d_v2,d_d1,
     6             d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     7             k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     8             k_t1_offset,k_t2_offset,k_t3_offset,
     9             k_l1_offset,k_l2_offset,k_l3_offset,
     1             k_tr1_offset,k_tr2_offset,k_tr3_offset)
              gsum = gsum - g
              call ccsdt_ir_g(axisA,axisB,g,
     1             d_tr1(axisA+islot),d_tr2(axisA+islot),
     2             d_tr3(axisA+islot),
     3             z_b1,z_b2,z_b3,
     5             d_a0,d_f1,d_v2,d_d1,
     6             d_t1,d_t2,d_t3,d_lambda1,d_lambda2,d_lambda3,
     7             k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     8             k_t1_offset,k_t2_offset,k_t3_offset,
     9             k_l1_offset,k_l2_offset,k_l3_offset,
     1             k_tr1_offset,k_tr2_offset,k_tr3_offset)
              gsum = gsum - g
c
              call deletefile(z_b3)
              call deletefile(z_b2)
              call deletefile(z_b1)
              call deletefile(z_a3)
              call deletefile(z_a2)
              call deletefile(z_a1)
            endif
            call deletefile(d_a0)
            alpha(axisA,axisB) = -gsum
          endif ! respaxis
        enddo ! axisB
      enddo ! axisA
      cpu=cpu+util_cpusec()
      wall=wall+util_wallsec()
c
      do i = 1, 3
        do j = 1, i
          alphaout(i,j) = alpha(i,j)
          alphaout(j,i) = alpha(i,j)
        enddo
      enddo
      alphaiso = (alpha(1,1)+alpha(2,2)+alpha(3,3))/3.0d0
      if (nodezero) then
        write(LuOut,9434) trim(mname)//" Imaginary-Frequency",omega,
     1    alpha(1,1),alpha(2,1),alpha(3,1),
     2    alpha(2,1),alpha(2,2),alpha(3,2),
     3    alpha(3,1),alpha(3,2),alpha(3,3),
     4    alphaiso
c       one line per diagonal (and any non-zero off-diagonal)
c       component, for regression testing
        do axisA = 1, 3
          do axisB = 1, axisA
            if (respaxis(axisA).and.respaxis(axisB).and.
     1          ((axisA.eq.axisB).or.
     2           (dabs(alpha(axisA,axisB)).gt.1.0d-8))) then
              write(LuOut,9437) trim(mname),axisname(axisA),
     1                          axisname(axisB),omega,
     2                          alpha(axisA,axisB)
            endif
          enddo
        enddo
        write(LuOut,9020) cpu,wall
        call util_flush(LuOut)
      endif
      call tce_alpha_debug(rtdb,"CCSDT Imaginary-Frequency",
     1  omega,alpha)
c
 9437 format(1x,A,' alpha(i*omega) ',A1,A1,' at i*',f10.5,
     1  ' = ',f20.10)
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9434 format(/,1x,A,' polarizability alpha(i*omega) / au',/
     1  1x,'Imaginary frequency = ',f15.7,' i / au',/
     2  1x,'------------------------------------------------------',/
     3  1x,'                   X                Y                Z',/
     4  1x,'------------------------------------------------------',/
     5  1x,'X      ',3f17.10,/
     6  1x,'Y      ',3f17.10,/
     7  1x,'Z      ',3f17.10,/
     8  1x,'------------------------------------------------------',/
     9  1x,'Isotropic   = ',f17.10,/
     1  1x,'------------------------------------------------------')
      return
      end
#endif
