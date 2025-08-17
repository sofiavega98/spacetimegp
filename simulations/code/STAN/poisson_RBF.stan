functions {
  // Custom Kronecker product function
matrix kronecker_product(matrix A, matrix B) {
  matrix[rows(A) * rows(B), cols(A) * cols(B)] C;
  int m;
  int n;
  int p;
  int q;
  m = rows(A);
  n = cols(A);
  p = rows(B);
  q = cols(B);
  
  for (i in 1:m) {
    for (j in 1:n) {
      int row_start;
      int row_end;
      int col_start;
      int col_end;
      
      // Correctly define row and column ranges
      row_start = (i - 1) * p + 1;
      row_end = (i - 1) * p + p;
      col_start = (j - 1) * q + 1;
      col_end = (j - 1) * q + q; // Fix: col_end should be (j - 1) * q + q
      
      // Assign submatrix
      C[row_start:row_end, col_start:col_end] = A[i, j] * B;
    }
  }
  
  return C;
}
}

data {
  int<lower=1> N;      // number of time points
  int<lower=1> D;      // number of units
  int<lower=1> n_k_f;  // number of latent functions for f
  vector[N] time_points; // time points (e.g., 1, 2, ..., N)
  //vector[D] x_coords;  // x-coordinates for spatial units (e.g., longitude)
  //vector[D] y_coords;  // y-coordinates for spatial units (e.g., latitude)
  
 
  int<lower=0> y[N * D];     // target variable (observations)
  int num_treated;           // number of treated units
  int control_idx[N * D - num_treated];   // indices for control units
  
  // Spatial part
  real H[D * D];       // Precomputed distance matrix for counties as a long vector
  int H_ind[D*N, D*N];     // Matrix of indices for accessing H
  matrix[D,D] distance_matrix;       // Precomputed distance matrix for counties as a long vector
}

transformed data {
  real sigma_intercept = 0.1;
}

parameters {
  real<lower=0> lengthscale_time;   // lengthscale for temporal kernel
  real<lower=0> lengthscale_space;  // lengthscale for spatial kernel
  real<lower=0> sigma_global;       // scale of global kernel
  //vector[N*D] z_global;               // latent variable for global GP
  row_vector[D] state_offset;       // offset for each unit

  real<lower=0> sigma_f;            // scale of f kernel
  //matrix[N*D, n_k_f] z_f;             // latent variables for f GP
  //matrix[n_k_f, D] k_f;             // latent function weights for f GP

  real intercept;
  vector[N * D] f_vec;                 // latent function values for GP
}

transformed parameters {
  matrix[N * D, N * D] K_global;
  matrix[N * D, N * D] L_global;
    
  // Covariance matrices using squared exponential kernels
  
  // Temporal kernel: squared exponential based on time points
  real time_points_vec[N] = to_array_1d(time_points);
  matrix[N, N] K_time = gp_exp_quad_cov(time_points_vec, sigma_global, lengthscale_time);

  // Spatial kernel: squared exponential based on Euclidean distances between county centroids (x and y coordinates)
  matrix[D, D] K_space;

    // RACHEL: IF YOU INPUT A NxN MATRIX OF PRE-COMPUTED SPATIAL DISTANCES FOR ALL PAIRS OF COUNTIES, COULDN'T YOU CREATE THIS MATRIX IN ONE LINE RATHER THAN NEEDING TO DO A LOOP?
    // E.G., K_space=sigma_global^2*exp(-.5*distance_matrix/square(lengthscale_space))
    // I'M GUESSING THAT WOULD BE FASTER
    // ALSO, DO YOU NEED TO MULTIPLY BY sigma_global^2 IN BOTH THE TIME AND SPACE KERNELS? I WOULD HAVE THOUGHT JUST ONE OR THE OTHER
  //for (i in 1:D) {
   // for (j in i:D) {
      //real dist_ij = sqrt(square(x_coords[i] - x_coords[j]) + square(y_coords[i] - y_coords[j]));
    //  real dist_ij = H[H_ind[i, j]];   // Access precomputed distance from H using H_ind
      
      // Apply squared exponential kernel based on Euclidean distance
     // K_space[i, j] = sigma_global^2 * exp(-0.5 * square(dist_ij) / square(lengthscale_space));
      
     // if (i != j) {
      //  K_space[j, i] = K_space[i, j];  // Ensure symmetry
     // }
    //}
//  }

  K_space=sigma_global^2*exp((-.5 * distance_matrix) / square(lengthscale_space));
  
  
  // Full covariance matrices (Kronecker product)
  //K_global = kronecker_product(K_space, K_time);

  // RACHEL: IDK IF USING THE CHOLESKY DECOMP IN THIS WAY (COMPUTING IT JUST SO YOU CAN USE multi_normal_cholesky RATHER THAN  multi_normal) SPEEDS UP THE CODE OR NOT 
  // COULD TRY IT WITH AND WITHOUT THAT TO SEE WHAT'S FASTER
  //L_global = cholesky_decompose(add_diag(K_global, rep_vector(1e-9, N * D)));
  
  
}

model {
  
  // Priors
  lengthscale_time ~ inv_gamma(5,5);
  lengthscale_space ~ inv_gamma(5,5);
  sigma_f ~ std_normal();
  sigma_global ~ std_normal();
  state_offset ~ std_normal();

  // GP prior on latent function f
  //f_vec ~ multi_normal_cholesky(rep_vector(0, N * D), L_global);
  
  // RACHEL: ANOTHER OPTION THAT WOULD PROBABLY BE QUICKER (BECAUSE IT INVOVLES SEPARATELY INVERTING TWO SMALLER MATRICES INSTEAD OF ONE LARGER ONE) WOULD BE TO DO
  f_vec ~ multi_normal_prec(rep_vector(0, N * D),kronecker_product(inverse(K_space),inverse(K_time)));

  
  // Likelihood with population offset
  // index in to only consider the likelihood of the units under control
  y[control_idx] ~ poisson_log(intercept  + f_vec[control_idx]);
  

}

generated quantities {
  matrix[N, D] f_samples;  // Posterior predictive samples for latent function f
  vector[N * D] log_lik;   // Log-likelihood for each observation
  matrix[N, D] f_draw;
  real export_sigma_global = sigma_global;
  real export_lengthscale_time = lengthscale_time;
  real export_lengthscale_space = lengthscale_space;
  {
    // Generate posterior predictive samples from Poisson distribution
    // RACHEL: FOR THE SIMULATIONS, IT SEEMS LIKE WE ONLY NEED THE POSTERIOR PREDICTIVE SAMPLES FOR THE TREATED UNITS AT POST-TREATMENT TIMES
    // FOR THE SAKE OF COMPUTATIONAL EFFICIENCY, I WOULD RECOMMEND ONLY COMPUTING/SAVING THOSE
    // ALSO, THINKING OF TROUBLESHOOTING THE PERFORMANCE ISSUES, I WOULD RECOMMEND CHECKING POST-PROCESSING CODE TO MAKE SURE THAT THE f_samples (WHICH I ASSUME GET VECTORIZED IN THE OUTPUT) ARE GETTING ASSIGNED TO THEIR PROPER POSITIONS IN THE MATRIX FOR POST-PROCESSING
    for (d in 1:D) {
      for (n in 1:N) {
        int idx = (d - 1) * N + n;
        f_samples[n, d] = poisson_log_rng(intercept +  f_vec[idx]);
      }
    }
    
    f_draw = to_matrix(f_vec, D, N)';  // Reshape f_vec to [N x D]
    // RACHEL: COULD JUST GET RID OF THIS PIECE FOR NOW IN THE INTEREST OF COMPUTATIONAL EFFICIENCY
    // Compute log-likelihood for each observation
    //for (n in 1:N) {
     // for (d in 1:D) {
      //  int idx = (n - 1) * D + d;
       // log_lik[idx] = poisson_log_lpmf(y[idx] | intercept + f_vec[idx]);
      //}
    //}
  }
}

