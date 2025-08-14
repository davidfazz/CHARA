# makefile - chara - david gallina 
#...............................................................................

ifeq ($(BUILD),mac)
  FC = gfortran
  FFLAGS = -O3 -C -fopenmp -framework Accelerate -fbounds-check
endif 
ifeq ($(BUILD),linux)
  FC = ifort 
  FFLAGS = -O3 -C -fopenmp -qmkl -no-wrap-margin
endif

# objects in source folder

OBJS = constants.o functions.o random.o main.o potential.o \
       lbfgs.o explore.o efol.o dpls1d.o open1d.o bintree.o reader.o

EXEC = ../bin
 
# Rules and Targets

.SUFFIXES: 
.SUFFIXES: .o .f .f90

.f90.o:
	$(FC) $(FFLAGS) -c  $<
.f.o:
	$(FC) $(FFLAGS) -c  $<
	
$(EXEC)/chara: $(OBJS)
	$(FC) $(FFLAGS) -o $(EXEC)/xc *.o $(LIBS)

clean: 
	rm -f $(OBJS) *.o *.mod
	
# dependencies

main.o:         constants.o functions.o random.o potential.o explore.o 
explore.o:		constants.o functions.o random.o potential.o lbfgs.o efol.o bintree.o reader.o
efol.o:      	constants.o functions.o potential.o
lbfgs.o:     	constants.o functions.o potential.o
potential.o:    constants.o functions.o dpls1d.o open1d.o 
dpls1d.o:    	constants.o functions.o random.o
open1d.o:		constants.o functions.o random.o
bintree.o:	    constants.o functions.o potential.o
random.o:      	constants.o
functions.o:    constants.o



