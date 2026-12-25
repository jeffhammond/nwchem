#$Id$

OBJ_OPTIMIZE =  tce_diis_cx.o tce_diis_cx2.o tce_jacobi_cx.o

LIB_INCLUDES = -I../include

LIBRARY = libtce.a

USES_BLAS = tce_diis_cx.F tce_diis_cx2.F

LIB_DEFINES = -DDEBUG_PRINT
#
# Possible #defines
#
#              -DDEBUG_PRINT          /* Debug printing routines */
#	       -DNOCOMMS              /* Turn off ALL communication calls */
#              -DBLOCK_TRANSF         /* Use block-transfer for comms calls */
#              -DOLD_AOBLOCK          /* Recover original AO blocking scheme */
#

HEADERS =

include ../../config/makefile.h
include ../../config/makelib.h

