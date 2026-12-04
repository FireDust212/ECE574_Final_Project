NVCC = nvcc
CC = gcc
CFLAGS = -O2 -Wall -g -fopenmp
CUDA_FLAGS = -std=c++14 -use_fast_math -prec-sqrt=false
LFLAGS = -lm -lpapi -fopenmp

all:   cap_calc_serial cap_calc_omp cap_calc_cuda

####

cap_calc_serial:	cap_calc_serial.o
		$(CC) -o cap_calc_serial cap_calc_serial.o $(LFLAGS)

cap_calc_serial.o:	cap_calc_serial.c
		$(CC) $(CFLAGS) -c cap_calc_serial.c

####

cap_calc_omp:	cap_calc_omp.o 
		$(CC) -o cap_calc_omp cap_calc_omp.o $(LFLAGS)

cap_calc_omp.o:	cap_calc_omp.c
		$(CC) $(CFLAGS) -c cap_calc_omp.c

####

cap_calc_cuda:	cap_calc_cuda.cu
		$(NVCC) -O2 $(CUDA_FLAGS) -o cap_calc_cuda cap_calc_cuda.cu -lm -lpapi

#cap_calc_cuda.o:	cap_calc_cuda.c
#		$(CC) $(CFLAGS) -c cap_calc_cuda.c

####

clean:
	       rm -f *~ *.o cap_calc_omp cap_calc_cuda cap_calc_serial \
			out.jpg


submit:
	tar -czvf ece_574_final_project_submit.tar.gz Makefile README *.c *.h

