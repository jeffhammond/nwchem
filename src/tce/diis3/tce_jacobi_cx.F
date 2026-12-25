c
c     Coupled (real, imaginary) Jacobi update for the complex linear
c     response equation (A - i*omega) T = -xi, T = Tr + i*Ti, whose
c     residuals are
c         Rr = A Tr + omega Ti + xi
c         Ri = A Ti - omega Tr .
c     With the diagonal approximation A = D (D = -denom) the 2x2 block
c     is inverted exactly:
c         Tr <- Tr - ( D Rr - omega Ri ) / (D**2 + omega**2)
c         Ti <- Ti - ( omega Rr + D Ri ) / (D**2 + omega**2)
c     The code is generated from tce_jacobi_ir{1,2,3}.F.
c
      subroutine tce_jacobi_cx1(d_r1,d_i1,d_t1,d_u1,
     1                          k_t1_offset,omega,damping)
c
c
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "sym.fh"
#include "util.fh"
#include "stdio.fh"
#include "errquit.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_diis.fh"
      integer d_r1
      integer d_t1
      integer d_i1
      integer d_u1
      integer l_i1,k_i1
      integer p1b
      integer h2b
      integer p1
      integer h2
      integer k_t1_offset
      integer size
      integer l_r1,k_r1
      integer i
      integer nprocs
      integer count
      integer next
      integer nxtask
      external nxtask
      logical noloadbalance
      logical nodezero         ! True if node 0
      double precision omega,damping,dd,den2,xr,xi
      double precision denom
c
c     ================
c     Loop over blocks
c     ================
c
      nodezero = (ga_nodeid().eq.0)
      noloadbalance = ((ioalg.eq.4).or.
     1                ((ioalg.eq.6).and.(.not.fileisga(d_r1))))
      nprocs = ga_nnodes()
      count = 0
      next = nxtask(nprocs,1)
      do p1b = noab+1,noab+nvab
        do h2b = 1,noab
          if (noloadbalance.or.(next.eq.count)) then
            if (int_mb(k_spin+p1b-1) .eq. int_mb(k_spin+h2b-1)) then 
            if ((.not.restricted).or.(int_mb(k_spin+p1b-1)
     1        +int_mb(k_spin+h2b-1).ne.4)) then
            if (ieor(int_mb(k_sym+p1b-1),int_mb(k_sym+h2b-1)).eq.
     &          irrep_x) then
              size = int_mb(k_range+p1b-1) * int_mb(k_range+h2b-1)
              if (.not.ma_push_get(mt_dbl,size,'rr1',l_r1,k_r1))
     1          call errquit('tce_jacobi_cx1: MA problem',0,MA_ERR)
              if (.not.ma_push_get(mt_dbl,size,'ri1',l_i1,k_i1))
     1  call errquit('tce_jacobi_cx1: MA problem',2,MA_ERR)
              call get_hash_block(d_r1,dbl_mb(k_r1),size,
     1          int_mb(k_t1_offset),((p1b-noab-1)*noab+h2b-1))
              call get_hash_block(d_i1,dbl_mb(k_i1),size,
     1          int_mb(k_t1_offset),((p1b-noab-1)*noab+h2b-1))
              i = 0
              do p1 = 1,int_mb(k_range+p1b-1)
               do h2 = 1,int_mb(k_range+h2b-1)
                i = i + 1
                denom = ( 
     1             -dbl_mb(k_evl_sorted+int_mb(k_offset+p1b-1)+p1-1)
     2             +dbl_mb(k_evl_sorted+int_mb(k_offset+h2b-1)+h2-1) 
     3                   )
                dd = -denom
                den2 = dd*dd + omega*omega
                xr = dbl_mb(k_r1+i-1)
                xi = dbl_mb(k_i1+i-1)
                dbl_mb(k_r1+i-1) = -damping*(dd*xr-omega*xi)
     1                           / den2
                dbl_mb(k_i1+i-1) = -damping*(omega*xr+dd*xi)
     1                           / den2
               enddo
              enddo
              call add_hash_block(d_t1,dbl_mb(k_r1),size,
     1          int_mb(k_t1_offset),((p1b-noab-1)*noab+h2b-1))
              call add_hash_block(d_u1,dbl_mb(k_i1),size,
     1          int_mb(k_t1_offset),((p1b-noab-1)*noab+h2b-1))
              if (nodezero.and.util_print('tr1',print_debug)) then
                call get_hash_block(d_t1,dbl_mb(k_r1),size,
     1          int_mb(k_t1_offset),((p1b-noab-1)*noab+h2b-1))
                call ma_print_compact(dbl_mb(k_r1),size,1,'tr1')
              endif
              if (.not.ma_pop_stack(l_i1))
     1  call errquit('tce_jacobi_cx1: MA problem',3,MA_ERR)
              if (.not.ma_pop_stack(l_r1))
     1          call errquit('tce_jacobi_cx1: MA problem',1,MA_ERR)
            endif
            endif
            endif
            next = nxtask(nprocs,1)
          endif
          count = count + 1
        enddo
      enddo
      next = nxtask(-nprocs,1)
      call ga_sync()
      return
      end

      subroutine tce_jacobi_cx2(d_r2,d_i2,d_t2,d_u2,
     1                          k_t2_offset,omega,damping)
c
c
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "sym.fh"
#include "util.fh"
#include "stdio.fh"
#include "errquit.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_diis.fh"
      integer d_r2
      integer d_t2
      integer d_i2
      integer d_u2
      integer l_i2,k_i2
      integer p1b
      integer p2b
      integer h3b
      integer h4b
      integer p1
      integer p2
      integer h3
      integer h4
      integer k_t2_offset
      integer size
      integer l_r2,k_r2
      integer i
      integer nprocs
      integer count
      integer next
      integer nxtask
      external nxtask
      logical noloadbalance
      logical nodezero         ! True if node 0
      double precision omega,damping,dd,den2,xr,xi
      double precision denom
c
c     ================
c     Loop over blocks
c     ================
c
      nodezero = (ga_nodeid().eq.0)
      noloadbalance = ((ioalg.eq.4).or. 
     1                ((ioalg.eq.6).and.(.not.fileisga(d_r2))))
      nprocs = ga_nnodes()
      count = 0
      next = nxtask(nprocs,1)
      do p1b = noab+1,noab+nvab
        do p2b = p1b,noab+nvab
          do h3b = 1,noab
            do h4b = h3b,noab
              if (noloadbalance.or.(next.eq.count)) then
                if (int_mb(k_spin+p1b-1)+int_mb(k_spin+p2b-1) 
     1            .eq. int_mb(k_spin+h3b-1)+int_mb(k_spin+h4b-1)) then
                if ((.not.restricted).or.
     1            (int_mb(k_spin+p1b-1)+int_mb(k_spin+p2b-1)+
     2            int_mb(k_spin+h3b-1)+int_mb(k_spin+h4b-1).ne.8)) then
                if (ieor(int_mb(k_sym+p1b-1),ieor(int_mb(k_sym+p2b-1),
     1            ieor(int_mb(k_sym+h3b-1),int_mb(k_sym+h4b-1))))
     2            .eq. irrep_x) then
                  size = int_mb(k_range+p1b-1) * int_mb(k_range+p2b-1)
     1                 * int_mb(k_range+h3b-1) * int_mb(k_range+h4b-1)
                  if (.not.ma_push_get(mt_dbl,size,'rr2',l_r2,k_r2))
     1              call errquit('tce_jacobi_cx2: MA problem',0,MA_ERR)
                  if (.not.ma_push_get(mt_dbl,size,'ri2',l_i2,k_i2))
     1  call errquit('tce_jacobi_cx2: MA problem',2,MA_ERR)
                  call get_hash_block(d_r2,dbl_mb(k_r2),size,
     1              int_mb(k_t2_offset),((((p1b-noab-1)*nvab+p2b-noab-1)
     2              *noab+h3b-1)*noab+h4b-1))
                  call get_hash_block(d_i2,dbl_mb(k_i2),size,
     1              int_mb(k_t2_offset),((((p1b-noab-1)*nvab+p2b-noab-1)
     2              *noab+h3b-1)*noab+h4b-1))
                  i = 0
                  do p1 = 1,int_mb(k_range+p1b-1)
                   do p2 = 1,int_mb(k_range+p2b-1)
                    do h3 = 1,int_mb(k_range+h3b-1)
                     do h4 = 1,int_mb(k_range+h4b-1)
                       i = i + 1
                denom = ( 
     1             -dbl_mb(k_evl_sorted+int_mb(k_offset+p1b-1)+p1-1)
     2             -dbl_mb(k_evl_sorted+int_mb(k_offset+p2b-1)+p2-1)
     3             +dbl_mb(k_evl_sorted+int_mb(k_offset+h3b-1)+h3-1) 
     4             +dbl_mb(k_evl_sorted+int_mb(k_offset+h4b-1)+h4-1) 
     5                   )
                dd = -denom
                den2 = dd*dd + omega*omega
                xr = dbl_mb(k_r2+i-1)
                xi = dbl_mb(k_i2+i-1)
                dbl_mb(k_r2+i-1) = -damping*(dd*xr-omega*xi)
     1                           / den2
                dbl_mb(k_i2+i-1) = -damping*(omega*xr+dd*xi)
     1                           / den2
                     enddo
                    enddo
                   enddo
                  enddo
                  call add_hash_block(d_t2,dbl_mb(k_r2),size,
     1              int_mb(k_t2_offset),((((p1b-noab-1)*nvab+p2b-noab-1)
     2              *noab+h3b-1)*noab+h4b-1))
                  call add_hash_block(d_u2,dbl_mb(k_i2),size,
     1              int_mb(k_t2_offset),((((p1b-noab-1)*nvab+p2b-noab-1)
     2              *noab+h3b-1)*noab+h4b-1))
                  if (nodezero.and.util_print('tr2',print_debug)) 
     1              then
                    call get_hash_block(d_t2,dbl_mb(k_r2),size,
     1              int_mb(k_t2_offset),((((p1b-noab-1)*nvab+p2b-noab-1)
     2              *noab+h3b-1)*noab+h4b-1))
                    call ma_print_compact
     2              (dbl_mb(k_r2),size,1,'tr2')
                  endif
                  if (.not.ma_pop_stack(l_i2))
     1  call errquit('tce_jacobi_cx2: MA problem',3,MA_ERR)
                  if (.not.ma_pop_stack(l_r2))
     1              call errquit('tce_jacobi_cx2: MA problem',1,MA_ERR)
                endif
                endif
                endif
                next = nxtask(nprocs,1)
              endif
              count = count + 1
            enddo
          enddo
        enddo
      enddo
      next = nxtask(-nprocs,1)
      call ga_sync()
      return
      end

      subroutine tce_jacobi_cx3(d_r3,d_i3,d_t3,d_u3,
     1                          k_t3_offset,omega,damping)
c
c
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "sym.fh"
#include "util.fh"
#include "stdio.fh"
#include "errquit.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_diis.fh"
      integer d_r3
      integer d_t3
      integer d_i3
      integer d_u3
      integer l_i3,k_i3
      integer p1b
      integer p2b
      integer p3b
      integer h4b
      integer h5b
      integer h6b
      integer p1
      integer p2
      integer p3
      integer h4
      integer h5
      integer h6
      integer k_t3_offset
      integer size
      integer l_r3,k_r3
      integer i
      integer nprocs
      integer count
      integer next
      integer nxtask
      external nxtask
      logical noloadbalance
      logical nodezero         ! True if node 0
      double precision omega,damping,dd,den2,xr,xi
      double precision denom
c
c     ================
c     Loop over blocks
c     ================
c
      nodezero = (ga_nodeid().eq.0)
      noloadbalance = ((ioalg.eq.4).or.
     1                ((ioalg.eq.6).and.(.not.fileisga(d_r3))))
      nprocs = ga_nnodes()
      count = 0
      next = nxtask(nprocs,1)
      do p1b = noab+1,noab+nvab
        do p2b = p1b,noab+nvab
          do p3b = p2b,noab+nvab
            do h4b = 1,noab
              do h5b = h4b,noab
                do h6b = h5b,noab
                  if (noloadbalance.or.(next.eq.count)) then
                    if (int_mb(k_spin+p1b-1)
     1                 +int_mb(k_spin+p2b-1)
     2                 +int_mb(k_spin+p3b-1)
     3              .eq.int_mb(k_spin+h4b-1)
     4                 +int_mb(k_spin+h5b-1)
     5                 +int_mb(k_spin+h6b-1)) then
                    if ((.not.restricted).or.
     1                 (int_mb(k_spin+p1b-1)
     2                 +int_mb(k_spin+p2b-1)
     3                 +int_mb(k_spin+p3b-1)
     4                 +int_mb(k_spin+h4b-1)
     5                 +int_mb(k_spin+h5b-1)
     6                 +int_mb(k_spin+h6b-1).ne.12)) then
                    if (ieor(int_mb(k_sym+p1b-1),
     1                  ieor(int_mb(k_sym+p2b-1),
     2                  ieor(int_mb(k_sym+p3b-1),
     3                  ieor(int_mb(k_sym+h4b-1),
     4                  ieor(int_mb(k_sym+h5b-1),
     5                  int_mb(k_sym+h6b-1)))))) .eq. irrep_x) then
                      size = int_mb(k_range+p1b-1)
     1                     * int_mb(k_range+p2b-1)
     2                     * int_mb(k_range+p3b-1)
     3                     * int_mb(k_range+h4b-1)
     4                     * int_mb(k_range+h5b-1)
     5                     * int_mb(k_range+h6b-1)
                      if (.not.ma_push_get(mt_dbl,size,'rr3',
     1                  l_r3,k_r3))
     2                  call errquit('tce_jacobi_cx3: MA problem',0,
     3                  MA_ERR)
                      if (.not.ma_push_get(mt_dbl,size,'ri3',l_i3,k_i3))
     1  call errquit('tce_jacobi_cx3: MA problem',2,MA_ERR)
                      call get_hash_block(d_r3,dbl_mb(k_r3),size,
     1                  int_mb(k_t3_offset),((((((p1b-noab-1)*nvab
     2                  +p2b-noab-1)*nvab+p3b-noab-1)*noab
     3                  +h4b-1)*noab+h5b-1)*noab+h6b-1))
                      call get_hash_block(d_i3,dbl_mb(k_i3),size,
     1                  int_mb(k_t3_offset),((((((p1b-noab-1)*nvab
     2                  +p2b-noab-1)*nvab+p3b-noab-1)*noab
     3                  +h4b-1)*noab+h5b-1)*noab+h6b-1))
                      i = 0
                      do p1 = 1,int_mb(k_range+p1b-1)
                        do p2 = 1,int_mb(k_range+p2b-1)
                          do p3 = 1,int_mb(k_range+p3b-1)
                            do h4 = 1,int_mb(k_range+h4b-1)
                              do h5 = 1,int_mb(k_range+h5b-1)
                                do h6 = 1,int_mb(k_range+h6b-1)
                                  i = i + 1
                denom = ( 
     1             -dbl_mb(k_evl_sorted+int_mb(k_offset+p1b-1)+p1-1)
     2             -dbl_mb(k_evl_sorted+int_mb(k_offset+p2b-1)+p2-1)
     3             -dbl_mb(k_evl_sorted+int_mb(k_offset+p3b-1)+p3-1)
     4             +dbl_mb(k_evl_sorted+int_mb(k_offset+h4b-1)+h4-1) 
     5             +dbl_mb(k_evl_sorted+int_mb(k_offset+h5b-1)+h5-1) 
     6             +dbl_mb(k_evl_sorted+int_mb(k_offset+h6b-1)+h6-1) 
     7                   )
                dd = -denom
                den2 = dd*dd + omega*omega
                xr = dbl_mb(k_r3+i-1)
                xi = dbl_mb(k_i3+i-1)
                dbl_mb(k_r3+i-1) = -damping*(dd*xr-omega*xi)
     1                           / den2
                dbl_mb(k_i3+i-1) = -damping*(omega*xr+dd*xi)
     1                           / den2
                                enddo
                              enddo
                            enddo
                          enddo
                        enddo
                      enddo
                      call add_hash_block(d_t3,dbl_mb(k_r3),size,
     1                  int_mb(k_t3_offset),((((((p1b-noab-1)*nvab
     2                  +p2b-noab-1)*nvab+p3b-noab-1)*noab
     3                  +h4b-1)*noab+h5b-1)*noab+h6b-1))
                      call add_hash_block(d_u3,dbl_mb(k_i3),size,
     1                  int_mb(k_t3_offset),((((((p1b-noab-1)*nvab
     2                  +p2b-noab-1)*nvab+p3b-noab-1)*noab
     3                  +h4b-1)*noab+h5b-1)*noab+h6b-1))
                      if (nodezero.and.util_print('tr3',print_debug))
     1                  then
                        call get_hash_block(d_t3,dbl_mb(k_r3),size,
     1                  int_mb(k_t3_offset),((((((p1b-noab-1)*nvab
     2                  +p2b-noab-1)*nvab+p3b-noab-1)*noab
     3                  +h4b-1)*noab+h5b-1)*noab+h6b-1))
                        call ma_print_compact
     1                  (dbl_mb(k_r3),size,1,'tr3')
                      endif
                      if (.not.ma_pop_stack(l_i3))
     1  call errquit('tce_jacobi_cx3: MA problem',3,MA_ERR)
                      if (.not.ma_pop_stack(l_r3))
     1                  call errquit('tce_jacobi_cx3: MA problem',1,
     2                  MA_ERR)
                    endif
                    endif
                    endif
                    next = nxtask(nprocs,1)
                  endif
                  count = count + 1
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      next = nxtask(-nprocs,1)
      call ga_sync()
      return
      end
