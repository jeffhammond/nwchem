c
c     CCSD dipole polarizability at imaginary frequencies, alpha(i*omega)
c
c     The linear response equation at the (complex) frequency i*omega,
c
c       (A - i*omega) T(i*omega) = -xi,
c
c     where A is the (real) CCSD Jacobian and xi the (real) property
c     gradient, is solved as the coupled real system for T = Tr + i Ti,
c
c       A Tr + omega Ti = -xi ,   A Ti - omega Tr = 0 ,
c
c     with a 2x2-block Jacobi preconditioner and DIIS over (Tr,Ti)
c     (ccsd_ir_iter), each frequency starting from the previous one.
c
c     The result is stored in the amplitude files of the real-frequency
c     response driver: the "+omega" slot of the frequency holds Re T and
c     the "-omega" slot holds Im T.
c
c     With T(+i*omega) = TR + i*TI and T(-i*omega) = TR - i*TI, and
c     real property operators, the linear-response function
c
c       alpha_AB(i*omega) = -1/2 * C^(+-omega) P(A,B) *
c            [ <0|(1+L)[A,T^B]|0> + 1/2 <0|(1+L)[[H,T^A(-w)],T^B(w)]|0> ]
c
c     is real and reduces to
c
c       alpha_AB = -1/2 * { sum_{+-} [ a1(A;TR^B) + a1(B;TR^A) ]
c                           + 2 [ a2(TR^A,TR^B) + a2(TI^A,TI^B) ] }
c
c     where a1 and a2 are the linear and quadratic terms of the
c     real-frequency code (alpha_1 and alpha_2).  At omega = 0 the
c     imaginary part vanishes and the real-frequency solver is used.
c
      subroutine ccsd_ir_alpha(rtdb,d_a0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_lambda1,d_lambda2,d_tr1,d_tr2,
     2           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_l1_offset,k_l2_offset,
     4           k_tr1_offset,k_tr2_offset,size_tr1,size_tr2)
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
      integer axis,omegacount,ibase,iprev
      double precision alphak(3,3,maxnumfreq)
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_lambda1,d_lambda2
      integer d_tr1(*),d_tr2(*)
      integer k_a0_offset
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_l1_offset,k_l2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer size_tr1(3),size_tr2(3)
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
            if (omega.eq.0.0d0) then
c             static limit: the response is real
              call ccsd_lr_iter(axis,ibase,0.0d0,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_tr1,d_tr2,
     2             k_f1_offset,k_v2_offset,k_d1_offset,
     3             k_t1_offset,k_t2_offset,k_tr1_offset,k_tr2_offset,
     4             size_tr1,size_tr2)
            else
              iprev = -1
              if (omegacount.gt.1) then
                if (afreq(omegacount-1).gt.0.0d0) iprev = ibase - 6
              endif
              call ccsd_ir_iter(axis,ibase,iprev,omega,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_tr1,d_tr2,
     2             k_f1_offset,k_v2_offset,k_d1_offset,
     3             k_t1_offset,k_t2_offset,k_tr1_offset,k_tr2_offset,
     4             size_tr1,size_tr2)
            endif
          endif ! respaxis(axis)
        enddo ! axis loop
c
        call ccsd_ir_alpha_eval(rtdb,omega,ibase,
     1       d_a0,d_f1,d_v2,d_d1,
     2       d_t1,d_t2,d_lambda1,d_lambda2,d_tr1,d_tr2,
     3       k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4       k_t1_offset,k_t2_offset,k_l1_offset,k_l2_offset,
     5       k_tr1_offset,k_tr2_offset,alphak(1,1,omegacount))
      enddo ! omegacount loop
c
      if (c6resp) call ccsd_ir_c6(alphak,'CCSD')
c
 9431 format(/,1x,'Imaginary frequency = ',f15.7,' i / au')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
      return
      end
c
c
c     Solve the coupled real/imaginary equations
c
c       Rr = A Tr + omega Ti + xi = 0
c       Ri = A Ti - omega Tr      = 0
c
c     (A - i*omega) (Tr + i Ti) = -xi for one axis and one omega > 0.
c     Slot ibase holds Re T and slot ibase+3 holds Im T.  The Jacobi
c     preconditioner is the 2x2 block [[D,-w],[w,D]] of the diagonal
c     part and DIIS acts on all four amplitude sets (tce_diis_cx2).
c     If iprev >= 0, the solution at the previous frequency (slot
c     iprev) is the starting guess.
c
      subroutine ccsd_ir_iter(axis,ibase,iprev,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_tr1,d_tr2,
     2           k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_tr1_offset,k_tr2_offset,
     4           size_tr1,size_tr2)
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
      integer cxdiis
      parameter (cxdiis=8)
      integer axis,ibase,iprev,iter,dummy
      integer rslot,zslot
      integer d_f1,d_v2,d_d1(3),d_t1,d_t2
      integer d_tr1(*),d_tr2(*)
      integer d_rr1(3),d_rr2(3),d_ri1(3),d_ri2(3)
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer size_tr1(3),size_tr2(3)
      double precision omega
      double precision cpu,wall
      double precision residual,rr1,rr2,ri1,ri2
      character*255 filename
      character*5 rr1filename(3)
      data rr1filename/'rr1x ','rr1y ','rr1z '/
      character*5 rr2filename(3)
      data rr2filename/'rr2x ','rr2y ','rr2z '/
      character*5 ri1filename(3)
      data ri1filename/'ri1x ','ri1y ','ri1z '/
      character*5 ri2filename(3)
      data ri2filename/'ri2x ','ri2y ','ri2z '/
      logical nodezero
c
      nodezero=(ga_nodeid().eq.0)
      rslot = ibase
      zslot = ibase + 3
c
      if (iprev.ge.0) then
c       warm start from the previous frequency
        call copyfile(d_tr1(axis+iprev),d_tr1(axis+rslot),
     1       size_tr1(axis))
        call copyfile(d_tr2(axis+iprev),d_tr2(axis+rslot),
     1       size_tr2(axis))
        call copyfile(d_tr1(axis+iprev+3),d_tr1(axis+zslot),
     1       size_tr1(axis))
        call copyfile(d_tr2(axis+iprev+3),d_tr2(axis+zslot),
     1       size_tr2(axis))
      else
        call tce_zero(d_tr1(axis+rslot),size_tr1(axis))
        call tce_zero(d_tr2(axis+rslot),size_tr2(axis))
        call tce_zero(d_tr1(axis+zslot),size_tr1(axis))
        call tce_zero(d_tr2(axis+zslot),size_tr2(axis))
      endif
      call tce_diis_cx_init()
      do iter=1,maxiter
        cpu=-util_cpusec()
        wall=-util_wallsec()
        if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSD-IR"
c
c       Rr = A Tr + omega Ti + xi
c
        call tce_filename(rr1filename(axis),filename)
        call createfile(filename,d_rr1(axis),size_tr1(axis))
        call tce_zero(d_rr1(axis),size_tr1(axis))
        call tce_filename(rr2filename(axis),filename)
        call createfile(filename,d_rr2(axis),size_tr2(axis))
        call tce_zero(d_rr2(axis),size_tr2(axis))
        call daxpyfile(1,omega,d_tr1(axis+zslot),d_rr1(axis),
     1       size_tr1(axis))
        call daxpyfile(1,omega,d_tr2(axis+zslot),d_rr2(axis),
     1       size_tr2(axis))
        call ccsd_o1(d_rr1(axis),d_d1(axis),d_t1,d_t2,
     1       k_tr1_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset)
        call eomccsd_x1_old(d_f1,d_rr1(axis),d_t1,d_t2,d_v2,
     1       d_tr1(axis+rslot),d_tr2(axis+rslot),k_f1_offset,
     2       k_tr1_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis))
        call reconcilefile(d_rr1(axis),size_tr1(axis))
        call tce_residual_tr1(d_rr1(axis),k_tr1_offset(axis),rr1)
        call ccsd_o2(d_rr2(axis),d_d1(axis),d_t1,d_t2,
     1       k_tr2_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset)
        call eomccsd_x2_old(d_f1,d_rr2(axis),d_t1,d_t2,d_v2,
     1       d_tr1(axis+rslot),d_tr2(axis+rslot),
     2       k_f1_offset,k_tr2_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis),
     5       size_tr1(axis),size_tr2(axis))
        call reconcilefile(d_rr2(axis),size_tr2(axis))
        call tce_residual_tr2(d_rr2(axis),k_tr2_offset(axis),rr2)
c
c       Ri = A Ti - omega Tr
c
        call tce_filename(ri1filename(axis),filename)
        call createfile(filename,d_ri1(axis),size_tr1(axis))
        call tce_zero(d_ri1(axis),size_tr1(axis))
        call tce_filename(ri2filename(axis),filename)
        call createfile(filename,d_ri2(axis),size_tr2(axis))
        call tce_zero(d_ri2(axis),size_tr2(axis))
        call daxpyfile(1,-omega,d_tr1(axis+rslot),d_ri1(axis),
     1       size_tr1(axis))
        call daxpyfile(1,-omega,d_tr2(axis+rslot),d_ri2(axis),
     1       size_tr2(axis))
        call eomccsd_x1_old(d_f1,d_ri1(axis),d_t1,d_t2,d_v2,
     1       d_tr1(axis+zslot),d_tr2(axis+zslot),k_f1_offset,
     2       k_tr1_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis))
        call reconcilefile(d_ri1(axis),size_tr1(axis))
        call tce_residual_tr1(d_ri1(axis),k_tr1_offset(axis),ri1)
        call eomccsd_x2_old(d_f1,d_ri2(axis),d_t1,d_t2,d_v2,
     1       d_tr1(axis+zslot),d_tr2(axis+zslot),
     2       k_f1_offset,k_tr2_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis),
     5       size_tr1(axis),size_tr2(axis))
        call reconcilefile(d_ri2(axis),size_tr2(axis))
        call tce_residual_tr2(d_ri2(axis),k_tr2_offset(axis),ri2)
c
        residual = max(rr1,rr2,ri1,ri2)
        cpu=cpu+util_cpusec()
        wall=wall+util_wallsec()
        if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
        if (residual .lt. thresh) then
          if (nodezero) write(LuOut,9410)
          call deletefile(d_ri2(axis))
          call deletefile(d_ri1(axis))
          call deletefile(d_rr2(axis))
          call deletefile(d_rr1(axis))
          call tce_diis_cx_init()
          return
        endif
        call tce_diis_cx2(cxdiis,omega,
     1       d_rr1(axis),d_rr2(axis),d_ri1(axis),d_ri2(axis),
     2       d_tr1(axis+rslot),d_tr2(axis+rslot),
     3       d_tr1(axis+zslot),d_tr2(axis+zslot),
     4       k_tr1_offset(axis),k_tr2_offset(axis),
     5       size_tr1(axis),size_tr2(axis))
        call deletefile(d_ri2(axis))
        call deletefile(d_ri1(axis))
        call deletefile(d_rr2(axis))
        call deletefile(d_rr1(axis))
        if (nodezero) call util_flush(LuOut)
      enddo ! iter loop
      call errquit('ccsd_ir_iter: maxiter exceeded',iter,CALC_ERR)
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
c     Evaluate alpha(i*omega) from Re T (slot ibase) and Im T
c     (slot ibase+3).
c
      subroutine ccsd_ir_alpha_eval(rtdb,omega,ibase,d_a0,d_f1,d_v2,
     1           d_d1,
     2           d_t1,d_t2,d_lambda1,d_lambda2,d_tr1,d_tr2,
     3           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_l1_offset,k_l2_offset,
     5           k_tr1_offset,k_tr2_offset,alphaout)
      implicit none
      integer ibase
#include "rtdb.fh"
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
c
      integer rtdb
      integer i,j,axisA,axisB,omegasign,islot
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_lambda1,d_lambda2
      integer d_tr1(*),d_tr2(*)
      integer k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_l1_offset,k_l2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer irrep_g
      parameter (irrep_g=0)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      double precision cpu,wall
      double precision alpha1,alpha2
      double precision alpha(3,3)
      double precision alphaout(3,3)
      double precision alphaiso
      character*1 axisname(3)
      data axisname/'X','Y','Z'/
      character*255 filename
      logical nodezero
c
      nodezero=(ga_nodeid().eq.0)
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
c
            call tce_filename('a0',filename)
            call createfile(filename,d_a0,1)
            call tce_zero(d_a0,1)
c
c           linear terms, with Re T, summed over the two signs of
c           the imaginary frequency (the imaginary parts cancel)
c
            do omegasign=1, 2
              irrep_d=irrep_a
              irrep_tr=irrep_b
              call alpha_1(d_d1(axisA),d_a0,d_t1,d_t2,
     1             d_tr1(axisB+ibase),d_tr2(axisB+ibase),
     2             d_lambda1,d_lambda2,
     3             k_d1_offset(axisA),k_a0_offset,
     4             k_t1_offset,k_t2_offset,
     5             k_tr1_offset(axisB),k_tr2_offset(axisB),
     6             k_l1_offset,k_l2_offset)
              alpha1=0.0d0
              call reconcilefile(d_a0,1)
              call get_block(d_a0,alpha1,1,0)
              call tce_zero(d_a0,1)
              if (axisA.eq.axisB) then
                alpha2=alpha1
              else
                irrep_d=irrep_b
                irrep_tr=irrep_a
                call alpha_1(d_d1(axisB),d_a0,d_t1,d_t2,
     1               d_tr1(axisA+ibase),d_tr2(axisA+ibase),
     2               d_lambda1,d_lambda2,
     3               k_d1_offset(axisB),k_a0_offset,
     4               k_t1_offset,k_t2_offset,
     5               k_tr1_offset(axisA),k_tr2_offset(axisA),
     6               k_l1_offset,k_l2_offset)
                alpha2=0.0d0
                call reconcilefile(d_a0,1)
                call get_block(d_a0,alpha2,1,0)
                call tce_zero(d_a0,1)
              endif
              alpha(axisA,axisB)=alpha(axisA,axisB)+alpha1+alpha2
            enddo ! omegasign
c
c           quadratic terms: Re*Re + Im*Im, counted twice
c           (the two orderings of the real-frequency code)
c
            irrep_tra=irrep_a
            irrep_trb=irrep_b
            call alpha_2(d_f1,d_a0,d_t1,d_t2,
     1           d_tr1(axisA+ibase),d_tr2(axisA+ibase),
     2           d_tr1(axisB+ibase),d_tr2(axisB+ibase),
     3           d_v2,d_lambda1,d_lambda2,k_f1_offset,k_a0_offset,
     4           k_t1_offset,k_t2_offset,
     5           k_tr1_offset(axisA),k_tr2_offset(axisA),
     6           k_tr1_offset(axisB),k_tr2_offset(axisB),k_v2_offset,
     7           k_l1_offset,k_l2_offset)
            if (omega.ne.0.0d0) then
              call alpha_2(d_f1,d_a0,d_t1,d_t2,
     1             d_tr1(axisA+islot),d_tr2(axisA+islot),
     2             d_tr1(axisB+islot),d_tr2(axisB+islot),
     3             d_v2,d_lambda1,d_lambda2,k_f1_offset,k_a0_offset,
     4             k_t1_offset,k_t2_offset,
     5             k_tr1_offset(axisA),k_tr2_offset(axisA),
     6             k_tr1_offset(axisB),k_tr2_offset(axisB),k_v2_offset,
     7             k_l1_offset,k_l2_offset)
            endif
            alpha1=0.0d0
            call reconcilefile(d_a0,1)
            call get_block(d_a0,alpha1,1,0)
            call deletefile(d_a0)
c           alpha_2(Re,Re)+alpha_2(Im,Im) is alpha1; its partner
c           ordering gives the same real part
            alpha(axisA,axisB)=alpha(axisA,axisB)+2.0d0*alpha1
            alpha(axisA,axisB)=-0.5d0*alpha(axisA,axisB)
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
        write(LuOut,9434) "CCSD Imaginary-Frequency",omega,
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
              write(LuOut,9437) axisname(axisA),axisname(axisB),omega,
     1                          alpha(axisA,axisB)
            endif
          enddo
        enddo
        write(LuOut,9020) cpu,wall
        call util_flush(LuOut)
      endif
      call tce_alpha_debug(rtdb,"CCSD Imaginary-Frequency",
     1  omega,alpha)
c
 9437 format(1x,'CCSD alpha(i*omega) ',A1,A1,' at i*',f10.5,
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
c
c
c     Casimir-Polder dispersion coefficient from alpha(i*omega) on the
c     quadrature of tce_c6_grid:
c
c       C6(like pair) = 3/pi  Int_0^oo  alpha(i w)**2  dw .
c
c     AVG uses the isotropic polarizability (trace/3), which is the
c     orientation-averaged C6; XX..YZ are the same integral of a single
c     tensor component and ANI that of the anisotropy.
c
      subroutine ccsd_ir_c6(alphak,label)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
      double precision alphak(3,3,maxnumfreq)
      character*(*) label
      double precision pi
      parameter (pi=3.14159265358979323846264338327950288419d0)
      integer k
      double precision c6(8),v(8),aiso,dani2
      character*4 cname(8)
      data cname/'XX  ','YY  ','ZZ  ','XY  ','XZ  ','YZ  ','AVG ',
     1           'ANI '/
      logical nodezero
      integer i
c
      nodezero=(ga_nodeid().eq.0)
      do i = 1, 8
        c6(i) = 0.0d0
      enddo
      do k = 1, anumfreq
        v(1) = alphak(1,1,k)
        v(2) = alphak(2,2,k)
        v(3) = alphak(3,3,k)
        v(4) = alphak(2,1,k)
        v(5) = alphak(3,1,k)
        v(6) = alphak(3,2,k)
        aiso = (v(1)+v(2)+v(3))/3.0d0
        dani2 = 0.5d0*((v(1)-v(2))**2+(v(2)-v(3))**2+(v(3)-v(1))**2)
     1        + 3.0d0*(v(4)**2+v(5)**2+v(6)**2)
        v(7) = aiso
        do i = 1, 7
          c6(i) = c6(i) + c6wt(k)*v(i)*v(i)
        enddo
        c6(8) = c6(8) + c6wt(k)*dani2
      enddo
      do i = 1, 8
        c6(i) = 3.0d0/pi*c6(i)
      enddo
      if (nodezero) then
        if (c6grid.eq.1) then
          write(LuOut,9500) label,'Gauss-Legendre',c6npts,c6w0
        else
          write(LuOut,9500) label,'Gauss-Chebyshev',c6npts,0.0d0
        endif
        do i = 1, 8
          if (respaxis(1).and.respaxis(2).and.respaxis(3)) then
            write(LuOut,9501) label,cname(i),c6(i)
          endif
        enddo
        write(LuOut,9502)
        call util_flush(LuOut)
      endif
 9500 format(/,1x,A,' Casimir-Polder dispersion coefficients',/,
     1  1x,'C6 = 3/pi Int alpha(i w)**2 dw,  ',A,' quadrature, ',i3,
     2  ' points, w0 = ',f8.4,/,
     3  1x,'--------------------------------------------------')
 9501 format(1x,A,' C6 ',A4,' = ',f20.10)
 9502 format(1x,'--------------------------------------------------')
      return
      end
