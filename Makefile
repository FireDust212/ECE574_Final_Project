CC = gcc
CFLAGS = -O2 -Wall -g -fopenmp
LFLAGS = -ljpeg -lm -lpapi -fopenmp

all:   cap_calc_serial cap_calc_coarse cap_calc_fine 

####

cap_calc_serial:	cap_calc_serial.o 
		$(CC) -o cap_calc_serial cap_calc_serial.o $(LFLAGS)

cap_calc_serial.o:	cap_calc_serial.c
		$(CC) $(CFLAGS) -c cap_calc_serial.c

####

cap_calc_coarse:	cap_calc_coarse.o 
		$(CC) -o cap_calc_coarse cap_calc_coarse.o $(LFLAGS)

cap_calc_coarse.o:	cap_calc_coarse.c
		$(CC) $(CFLAGS) -c cap_calc_coarse.c

####

cap_calc_fine:	cap_calc_fine.o
		$(CC) -o cap_calc_fine cap_calc_fine.o $(LFLAGS)

cap_calc_fine.o:	cap_calc_fine.c
		$(CC) $(CFLAGS) -c cap_calc_fine.c

####

clean:
	       rm -f *~ *.o cap_calc_coarse cap_calc_fine cap_calc_serial \
			out.jpg


submit:
	tar -czvf ece_574_final_project_submit.tar.gz Makefile README *.c *.h

