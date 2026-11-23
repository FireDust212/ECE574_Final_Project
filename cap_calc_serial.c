/* 
 * ECE 574 Cluster Computing Final Project
 * Ash Lane, Atticus Foster
 *
 * Code adapted from ECE 563 HW02 code written in MATLAB.
 * 
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// Defining constants
#define D (1e-6)	// size of grid gap
#define GRID_SIZE (500)	// grid dimensions
#define EPS0 (8.85e-12)	// epsilon_0, the permutivity of free space
#define GAP (2)		// Gap between capacitor plates
#define TOL (1e-3)	// Tolerance


// Function for indexing into the arrays
int idx(int x, int y, int z) {
	return (y * GRID_SIZE * GRID_SIZE) + (x * GRID_SIZE) + z;
}

int main(){
	// Variables
	float err, max_err = 1;
	int i = 0;
	float *v1, *v2, *v, *v_old; // Grid arays

	// Set up the two plates
	

	// Allocate the grid
	v1 = calloc(GRID_SIZE * GRID_SIZE * GRID_SIZE, sizeof(float));
	v2 = calloc(GRID_SIZE * GRID_SIZE * GRID_SIZE, sizeof(float));

	// Initialize the "hot" plate
	

	/* ----- Iterative calculation ----- */
	while (max_err > TOL){
		i++;
		max_err = -1;
		// To make our lives easier (debatably), we are
		// using v1 and v2 to hold the grid values, but
		// are updating which one v and v_old point to.
		// This should cut down on memory copying
		if (i%2) {
			v = v1;
			v_old = v2;
		}
		else {
			v = v2;
			v_old = v1;
		}

		// --- Calculations start here
		// Average the voltages
		for (int x=1; x<GRID_SIZE-1; x++) {
			for (int y=1; y<GRID_SIZE-1; y++) {
				for(int z=1; z<GRID_SIZE-1; z++) {
					v[idx(x,y,z)] = (
							v_old[idx(x-1,y,z)] +
							v_old[idx(x+1,y,z)] +
							v_old[idx(x,y-1,z)] +
							v_old[idx(x,y+1,z)] +
							v_old[idx(x,y,z-1)] +
							v_old[idx(x,y,z+1)]
							) / 6;
					// Calculate error
					err = fabs(v[idx(x,y,z)] - v_old[idx(x,y,z)]);
					if (err > max_err) max_err = err;
				}
			}
		}
		// TODO: reset plate potentials

		// DEBUG
		printf("i: %d,\t max_err: %f\n", i, max_err);
	}

	/* ----- Calculating Capacitance ----- */
	// Electric field
	// Energy density over full domain
	// Energy density over capacitor area
	// Capacitance
	

	printf("Hello World\n");
	return 0;
}
