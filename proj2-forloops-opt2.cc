/*
 * This program reads a matrix from an HDF5 file and estimates the dominant eigenvalue using the power method.
 * This version uses one OpenMP parallel region and uneven row blocks.
*/
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <omp.h>
#include "wtime.c"
#include <hdf5.h>

// Check return values from HDF5 routines
#define CHKERR(status, name) \
    if ((status) < 0) { \
        fprintf(stderr, "Error: failure in %s\n", name); \
        exit(EXIT_FAILURE); \
    }

// Macro to index matrices in column-major (Fortran) order
#define IDX(i,j,stride) ((i)+(j)*(stride))  // column major

void decompose1d(int n, int m, int i, int* s, int* e) {
    // split rows into almost equal parts
    const int length = n / m;
    const int deficit = n % m;
    *s = i * length + (i < deficit ? i : deficit);
    *e = *s + length - (i < deficit ? 0 : 1);
    if ((*e >= n) || (i == m - 1)) *e = n - 1;
}

void read_matrix_hdf5(char* fname, const char* name, double** A, int& n) {
    // read the matrix from the file and store it in column-major order
    hid_t file_id, dataset_id, file_dataspace_id;
    herr_t status;
    hsize_t dims[2];
    int rank;
    int ndims;
    hsize_t num_elem;

    //open the file
    file_id = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
    CHKERR(file_id, "H5Fopen");

    //open the dataset
    dataset_id = H5Dopen(file_id, name, H5P_DEFAULT);
    CHKERR(dataset_id, "H5Dopen");

    //determine the dimensions of the dataset
    file_dataspace_id = H5Dget_space(dataset_id);
    CHKERR(file_dataspace_id, "H5Dget_space");
    rank  = H5Sget_simple_extent_ndims(file_dataspace_id);
    ndims = H5Sget_simple_extent_dims(file_dataspace_id, dims, nullptr);
    if (rank != 2) {
        fprintf(stderr, "Error: dataset is not 2-dimensional\n");
        exit(EXIT_FAILURE);
    }
    if(ndims < 0) {
        fprintf(stderr, "Error: unable to determine the dimensions of the dataset\n");
        exit(EXIT_FAILURE);
    }

    //allocate memory for the matrix
    num_elem = H5Sget_simple_extent_npoints(file_dataspace_id);
    *A = new double[num_elem];
    if(dims[0] != dims[1]) {
        fprintf(stderr, "Error: dataset is not square\n");
        exit(EXIT_FAILURE);
    }
    n = (int)dims[0];

    //read the dataset into the matrix
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, *A);
    CHKERR(status, "H5Dread");

    //close resources
    status = H5Sclose(file_dataspace_id); CHKERR(status, "H5Sclose");
    status = H5Dclose(dataset_id); CHKERR(status, "H5Dclose");
    status = H5Fclose(file_id); CHKERR(status, "H5Fclose");
}

int power_method(double* A, int n, double tol, int max_iter, double* lambda, int* iters, double* iter_time, int verbose) {
    omp_set_dynamic(0);
    int num_threads = omp_get_max_threads();

    double* x = new double[n];
    double* y = new double[n];
    double* partial_lambda = new double[num_threads];
    double* partial_norm = new double[num_threads];

    double lambda_new = 0.0;
    double lambda_old = 2.0 * tol;
    double delta = fabs(lambda_new - lambda_old);
    double norm_sum = 0.0;
    int iter = 0;
    double start_time = 0.0;
    double end_time = 0.0;
    int done = 0;

    #pragma omp parallel shared(A, x, y, n, tol, max_iter, lambda_new, lambda_old, delta, norm_sum, iter, start_time, end_time, done, verbose, num_threads, partial_lambda, partial_norm)
    {
        int rank = omp_get_thread_num();
        int first, last;
        decompose1d(n, num_threads, rank, &first, &last);
        int length = last - first + 1;

        // initialize x
        double local_norm = 0.0;
        for(int i = first; i <= last; i++) {
            x[i] = 1.0;
            local_norm += x[i] * x[i];
        }
        partial_norm[rank] = local_norm;
        #pragma omp barrier

        #pragma omp single
        {
            norm_sum = 0.0;
            for(int i = 0; i < num_threads; i++) {
                norm_sum += partial_norm[i];
            }
        }

        double scale = 1.0 / sqrt(norm_sum);
        for(int i = first; i <= last; i++) {
            x[i] *= scale;
        }

        #pragma omp barrier
        #pragma omp single
        {
            start_time = wtime();
        }

        while(!done) {
            // compute y = A*x
            for(int i = first; i <= last; i++) {
                double sum = 0.0;
                for(int j = 0; j < n; j++) {
                    sum += A[IDX(i,j,n)] * x[j];
                }
                y[i] = sum;
            }

            double local_lambda = 0.0;
            local_norm = 0.0;
            for(int i = first; i <= last; i++) {
                local_lambda += x[i] * y[i];
                local_norm += y[i] * y[i];
            }
            partial_lambda[rank] = local_lambda;
            partial_norm[rank] = local_norm;
            #pragma omp barrier

            #pragma omp single
            {
                lambda_old = lambda_new;
                lambda_new = 0.0;
                norm_sum = 0.0;
                for(int i = 0; i < num_threads; i++) {
                    lambda_new += partial_lambda[i];
                    norm_sum += partial_norm[i];
                }
            }
            #pragma omp barrier

            double norm_y = sqrt(norm_sum);
            for(int i = first; i <= last; i++) {
                x[i] = y[i] / norm_y;
            }

            #pragma omp barrier
            #pragma omp single
            {
                iter++;
                delta = fabs(lambda_new - lambda_old);
                if (verbose) {
                    printf("%3d: lambda = %12.9f, delta = %.4e\n", iter, lambda_new, delta);
                }
                done = (delta < tol || iter > max_iter);
            }
            #pragma omp barrier
        }

        #pragma omp single
        {
            end_time = wtime();
        }

        (void) length;
    }

    //report results
    *iter_time = end_time - start_time;
    *lambda = lambda_new;
    *iters = iter;

    delete[] x;
    delete[] y;
    delete[] partial_lambda;
    delete[] partial_norm;
    return EXIT_SUCCESS;
}

int usage(char *progname) {
    fprintf(stderr, "Usage: %s [-q] [-v] [-e tol] [-m maxiter] filename\n", progname);
    return EXIT_FAILURE;
}

int main(int argc, char *argv[]) {
    double* A; // pointer to the matrix stored in column-major order
    int n; // number of rows in the matrix

    char* filename = NULL; // name of the file containing the matrix
    int verbose = 0; // flag for verbose output
    double tol = 1e-6; // tolerance for convergence
    int max_iter = 1000; // maximum number of iterations
    int quiet = 0; // flag for quiet output

    //parse the command line arguments
    int ch;
    while((ch = getopt(argc, argv, "e:m:qv")) != -1) {
        switch(ch) {
            case 'e':
                tol = atof(optarg);
                break;
            case 'm':
                max_iter = atoi(optarg);
                break;
            case 'q':
                quiet = 1;
                break;
            case 'v':
                verbose = 1;
                break;
            default:
                usage(argv[0]);
                return EXIT_FAILURE;
        }
    }

    if (optind >= argc) {
        usage(argv[0]);
        return EXIT_FAILURE;
    }
    filename = argv[optind];

    double start_time = wtime();
    read_matrix_hdf5(filename, "/A/value", &A, n);
    double end_time = wtime();
    double read_time = end_time - start_time;

    //call the power method
    double lambda;
    int iters;
    double compute_time;
    int status = power_method(A, n, tol, max_iter, &lambda, &iters, &compute_time, verbose);
    if (status != EXIT_SUCCESS) {
        delete[] A;
        return status;
    }

    //report
    if (iters > max_iter) {
        fprintf(stderr, "*** WARNING ****: maximum number of iterations exceeded\n");
    }

    if (quiet) {
        printf("%5d x %5d %5d %10.6f %10.6f %10.6f\n", n, n, iters, lambda, read_time, compute_time);
    } else {
        printf("matrix dimensions: %d x %d; tolerance: %8.4e; max iterations: %d\n",
            n, n, tol, max_iter);
        printf("elapsed HDF5 read time = %10.6f seconds\n", read_time);
        printf("elapsed compute time   = %10.6f seconds\n", compute_time);
        printf("eigenvalue = %.6f found in %d iterations\n", lambda, iters);
    }

    delete[] A;
    return EXIT_SUCCESS;
}
