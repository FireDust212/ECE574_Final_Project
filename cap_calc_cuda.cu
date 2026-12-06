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
#include <string.h> // For memcpy

#include <papi.h>

// Defining constants
#define D 1e-6	// size of grid cells
#define GRID_SIZE 500	// grid dimensions
#define EPS0 8.85e-12	// epsilon_0, the permutivity of free space
#define GAP 2		// Air gap between capacitor plates
#define TOL 1e-3	// Tolerance

// Function for indexing into the arrays
int idx(int x, int y, int z) {
	return ((x * GRID_SIZE * GRID_SIZE) + (y * GRID_SIZE) + z);
}

// to set a big chunk of data to one value, in cuda
__global__ void cuda_set_chunk(float *v, int x_start, int x_end, int y_start, int y_end, int z_start, int z_end, float value)
{
	//get index within CUDA
	int i = blockIdx.x*blockDim.x+threadIdx.x;
	int z = i%GRID_SIZE;
	int y = (i/GRID_SIZE)%GRID_SIZE;
	int x = i/(GRID_SIZE*GRID_SIZE);

	//regular if statement of usualness
	if
	(
		z < z_start ||
		z > z_end ||
		y < y_start ||
		y > y_end ||
		x < x_start ||
		x > x_end
	)
		return;
	v[i] = value;
}
//function to average the voltages on each iteration
__global__ void cuda_avg_voltage(float *cuda_v, float *cuda_v_old)
{
        int i = blockIdx.x*blockDim.x+threadIdx.x;
        int z = i%GRID_SIZE;
        int y = (i/GRID_SIZE)%GRID_SIZE;
        int x = i/(GRID_SIZE*GRID_SIZE);

	//xsize, ysize, and zsize are all GRID_SIZE, which in this case is 500
	//skip edges
        if
	(
		z < 1 ||
		z > (GRID_SIZE - 1) ||
		y < 1 ||
		y > (GRID_SIZE - 1) ||
		x < 1 ||
		x > (GRID_SIZE - 1)
	)
		return;

	//perform average calculation
	cuda_v[i] = (
		cuda_v_old[i-1] +
		cuda_v_old[i+1] +
		cuda_v_old[i-GRID_SIZE] +
		cuda_v_old[i+GRID_SIZE] +
		cuda_v_old[i-GRID_SIZE*GRID_SIZE] +
		cuda_v_old[i+GRID_SIZE*GRID_SIZE]
		) / 6.0f;
}

__global__ void cuda_error_calc(float *cuda_error, float *cuda_v, float *cuda_v_old)
{
	int i = blockIdx.x*blockDim.x+threadIdx.x;
	cuda_error[i] = fabs(cuda_v[i] - cuda_v_old[i]);
}

//function to calculate the electric field from the voltage gradient
__global__ void cuda_e_field_calc(float *cuda_v, float *cuda_f2)
{
        int i = blockIdx.x*blockDim.x+threadIdx.x;
        int z = i%GRID_SIZE;
        int y = (i/GRID_SIZE)%GRID_SIZE;
        int x = i/(GRID_SIZE*GRID_SIZE);

        //xsize, ysize, and zsize are all GRID_SIZE, which in this case is 500
        //skip edges
        if
        (
                z < 1 ||
                z > (GRID_SIZE - 1) ||
                y < 1 ||
                y > (GRID_SIZE - 1) ||
                x < 1 ||
                x > (GRID_SIZE - 1)
        )
                return;

        //perform gradient calculation
	float x_grad = (cuda_v[i+GRID_SIZE*GRID_SIZE] - cuda_v[i-GRID_SIZE*GRID_SIZE]) / (2*D);
	float y_grad = (cuda_v[i+GRID_SIZE] - cuda_v[i-GRID_SIZE]) / (2*D);
	float z_grad = (cuda_v[i+1] - cuda_v[i-1]) / (2*D);

	cuda_f2[((x * GRID_SIZE * GRID_SIZE) + (y * GRID_SIZE) + z)] = (x_grad * x_grad) + (y_grad * y_grad) + (z_grad * z_grad);
}


int main(){
	// PAPI timing setup
	PAPI_library_init(PAPI_VER_CURRENT);
	long long start_time, stop_time,
	     hot_init, iterative_start,
	     electric_field, cap_area;

	start_time=PAPI_get_real_usec();

	// Variables
	float  max_err = 1;
	int i = 0;
	float *v,  *error, *cuda_v, *cuda_v_old, *cuda_error; // Grid arays

	/* ----- Set up the two plates ----- */
	// Top section of T shaped plate
	int t_top_x0 = 250-12;
	int t_top_x1 = t_top_x0 + 24;
	int t_top_y0 = 250 + 12 + floor(GAP/2);
	int t_top_y1 = t_top_y0 + 4;

	// Middle section of T shaped plate
	int t_mid_x0 = 250 - 2;
	int t_mid_x1 = t_mid_x0 + 4;
	int t_mid_y0 = t_top_y0 - 25;
	int t_mid_y1 = t_top_y0;

	// Floor of blue section
	int u_flor_x0 = t_top_x0;
	int u_flor_x1 = t_top_x1;
	int u_flor_y0 = t_top_y0 - 25 - GAP - 5;
	int u_flor_y1 = u_flor_y0 + 4;

	// Blue left wall x
	int u_l_wall_x0 = u_flor_x0;
	int u_l_wall_x1 = u_l_wall_x0 + 4;

	// Blue right wall x
	int u_r_wall_x0 = u_flor_x1 - 4;
	int u_r_wall_x1 = u_r_wall_x0 + 4;

       	// Blue wall y
	int u_wall_y0 = u_flor_y1 + 1;
	int u_wall_y1 = u_wall_y0 + 24;

	// Constant in z direction
	int z0 = 250 - 9;
	int z1 = z0 + 19;

	/* ----- Allocate the grid ----- */
	int arraysize = GRID_SIZE*GRID_SIZE*GRID_SIZE;
	v = (float *)calloc(arraysize, sizeof(float));
	error = (float *)malloc(arraysize*sizeof(float));

        //CUDA
        //allocate memory for two different fields
        cudaMalloc((void **)&cuda_v,arraysize*sizeof(float));
        cudaMalloc((void **)&cuda_v_old,arraysize*sizeof(float));
        cudaMalloc((void **)&cuda_error,arraysize*sizeof(float));
	// Copy memory
	cudaMemcpy(cuda_v,v,arraysize*sizeof(float),cudaMemcpyHostToDevice);
	cudaDeviceSynchronize();

	// Initialize the "hot" plate
	hot_init=PAPI_get_real_usec();

        //T
        cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, t_top_x0, t_top_x1, t_top_y0, t_top_y1, z0, z1, 1.0f);
        cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, t_mid_x0, t_mid_x1, t_mid_y0, t_mid_y1, z0, z1, 1.0f);
	cudaDeviceSynchronize();

	/* ----- Iterative calculation ----- */
	iterative_start=PAPI_get_real_usec();

	//while (max_err > TOL){
	while (i<200){
		i++;
		max_err = -1;

		// Store previous voltage values
		cudaMemcpy(cuda_v_old,cuda_v,arraysize*sizeof(float),cudaMemcpyDeviceToDevice);

		//perform CUDA calculation
		cuda_avg_voltage<<<(arraysize+255)/256,256>>>(cuda_v,cuda_v_old);

		//T
		cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, t_top_x0, t_top_x1, t_top_y0, t_top_y1, z0, z1, 1.0f);
                cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, t_mid_x0, t_mid_x1, t_mid_y0, t_mid_y1, z0, z1, 1.0f);

		//U
                cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, u_flor_x0, u_flor_x1, u_flor_y0, u_flor_y1, z0, z1, 0.0f);
                cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, u_l_wall_x0, u_l_wall_x1, u_wall_y0, u_wall_y1, z0, z1, 0.0f);
                cuda_set_chunk<<<(arraysize+255)/256,256>>>(cuda_v, u_r_wall_x0, u_r_wall_x1, u_wall_y0, u_wall_y1, z0, z1, 0.0f);
/*
                cuda_error_calc<<<(arraysize+255)/256,256>>>(cuda_error, cuda_v, cuda_v_old);

                //pull out error array (probably slow, this is maybe temporary)
                cudaMemcpy(error,cuda_error,arraysize*sizeof(float),cudaMemcpyDeviceToHost);

		// Error calc
		for (int j=0; j<arraysize; j++) {
			// Calculate error
			if (error[j] > max_err) {
				max_err = error[j];
			}
		}
*/
		printf("i: %d,\t max_err: %f\n", i, max_err); // DEBUG
	}

	//retrieve voltage averaging data
	cudaMemcpy(v,cuda_v,arraysize*sizeof(float),cudaMemcpyDeviceToHost);

	electric_field=PAPI_get_real_usec();

	/* ----- Calculating Capacitance ----- */
	// Electric field
	// We need F2 = |E|^2 -> sum of (x gradient squared + y gradient squared + z gradient squared)
	float *f2, *cuda_f2;
	float sum = 0;

	f2 = (float *)calloc(arraysize, sizeof(float));
        cudaMalloc((void **)&cuda_f2,arraysize*sizeof(float));
	
	// Calculate the f2 array
	cuda_e_field_calc<<<(arraysize+255)/256,256>>>(cuda_v,cuda_f2);
	cudaMemcpy(f2,cuda_f2,arraysize*sizeof(float),cudaMemcpyDeviceToHost);

	// Get the sum over all of f2
	for (int i=0; i < arraysize; i++) {
		sum += f2[i];
	}

	// Energy density over full domain
	float Wf = 0.5f * EPS0 * sum * D * D * D;
	float Cf = 2 * Wf;

	// Energy density over capacitor area
	cap_area=PAPI_get_real_usec();

	// Sum of capacitor area
	sum = 0;
	for (int x = 150; x <= 350; x++) {
		for(int y = 150; y<=350; y++) {
			for (int z = 246; z<=256; z++) {
				sum += f2[idx(x,y,z)];
			}
		}
	}
	float Wl = 0.5 * EPS0 * sum * D * D * D;
	float Cl = 2 * Wl;

	stop_time=PAPI_get_real_usec();

	printf("----------\n");
	printf("Distance: %d\n", GAP);
	printf("Wf: %e\tCf: %e\n", Wf, Cf);
	printf("Wl: %e\tCl: %e\n", Wl, Cl);
	printf("----------\n\n");

	printf("Timing results:\n");
	printf("Total time:                   \t%lld\n", stop_time-start_time);
	printf("Time to initialize hot plate: \t%lld\n", iterative_start-hot_init);
	printf("Iterative voltage calculation:\t%lld\n", electric_field-iterative_start);
	printf("Electric field calculation:   \t%lld\n", cap_area-electric_field);
	printf("Capacitance calculation:      \t%lld\n\n", stop_time-cap_area);

	return 0;
}
