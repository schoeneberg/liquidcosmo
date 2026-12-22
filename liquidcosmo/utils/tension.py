import numpy as np
import scipy.special


# TODO :: allow sigma=None, cov=None, by just using KDE integration over p(x)>p(mu)
def tension_shift_gaussian_1D(X1, weights, mu, sigma, N_std=8, N_grid=2000):
  """
  Computes tension shift in 1D, compared to a Gaussian (mu,sigma)

  Parameters:
  -----------
  X1 : input array, shape (M, 1)
    Input sample points
  weights : input_array, shape (M,)
    Input sample weights
  mu : array-like, shape (2,)
      Mean vector [mu_x, mu_y] of the target Gaussian.
  cov : array-like, shape (2, 2)
      Covariance matrix of the target Gaussian.
  N_std : float
      Number of standard deviations for grid extent.
  N_grid : int
      Number of grid points per dimension (total grid points = N_grid**2).
  """
  X1 = np.asarray(X1)
  weights = np.asarray(weights)

  # Normalize weights just in case
  weights = weights / np.sum(weights)

  # 1. Define the difference posterior p(Delta)
  # Delta = mu - X1_sample, with variance = sigma^2
  def p_delta(d):
      component_densities = (1.0 / (np.sqrt(2 * np.pi) * sigma)) * np.exp(-0.5 * ((d - (mu - X1)) / sigma) ** 2)
      return np.sum(weights * component_densities)

  # 2. Evaluate the density at the "no-shift" condition (Delta = 0)
  D_0 = p_delta(0.0)

  # 3. Integrate p(Delta) where the density is greater than D_0
  # To do this numerically in 1D, we find the boundaries where p(Delta) == D_0.
  # For safe numerical integration, we define a wide grid around the meaningful area.
  mean_delta = mu - np.average(X1, weights=weights)
  std_delta = np.sqrt(sigma**2 + np.cov(X1, aweights=weights))

  grid = np.linspace(mean_delta - N_std * std_delta, mean_delta + N_std * std_delta, N_grid)
  pdf_values = np.array([p_delta(d) for d in grid])

  # Integrate the regions where the PDF is strictly greater than D_0
  # (i.e., regions more compatible with the data than no-shift)
  dx = grid[1] - grid[0]
  P_compatible = np.sum(pdf_values[pdf_values > D_0]) * dx

  # Bound P_compatible due to numerical grid resolution limits [0, 1]
  P_compatible = min(max(P_compatible, 0.0), 1.0)

  # 4. Convert the inside-volume probability to a standard normal sigma shift
  # If D_0 is the peak, P_compatible -> 0, tension -> 0.
  # If D_0 is deep in the tail, P_compatible -> 1, tension -> high.
  sigma_tension = np.sqrt(2.0) * scipy.special.erfinv(P_compatible)

  return sigma_tension
def tension_shift_gaussian_2D(X, weights, mu, cov, N_std=5, N_grid=200):
  """
  Computes tension shift in 2D, compared to a Gaussian with (mu, cov)

  Parameters:
  -----------
  X : input array, shape (M, 2)
    Input sample points
  weights : input_array, shape (M,)
    Input sample weights
  mu : array-like, shape (2,)
      Mean vector [mu_x, mu_y] of the target Gaussian.
  cov : array-like, shape (2, 2)
      Covariance matrix of the target Gaussian.
  N_std : float
      Number of standard deviations for grid extent.
  N_grid : int
      Number of grid points per dimension (total grid points = N_grid**2).
  """

  # 1) Input normalization
  X1 = np.asarray(X1) # should be (M,2)
  weights = np.asarray(weights)

  weights = weights / np.sum(weights)  # Shape (M,)

  mu = np.asarray(mu)
  cov = np.asarray(cov)

  # 2. Vectorized p(Delta) evaluation using Gaussian mixture density
  # Delta = mu - X1_sample, components centered at (mu - X1[i]) with covariance 'cov'
  centers = mu - X1  # Shape (M, 2)

  def p_delta(pts):
      """
      pts: shape (K, 2) grid points
      Returns KDE density at each point, shape (K,)
      """
      # Distances from all grid points to all mixture centers: shape (K, M, 2)
      diff = pts[:, np.newaxis, :] - centers[np.newaxis, :, :]

      # Mahalanobis-like quadratic form: diff @ inv(cov) @ diff^T
      inv_cov = np.linalg.inv(cov)
      quad = np.einsum('kmi,ij,kmj->km', diff, inv_cov, diff)

      # Multivariate normal PDF prefactor
      det_cov = np.linalg.det(cov)
      norm_const = 1.0 / (2.0 * np.pi * np.sqrt(det_cov))

      # Component densities: shape (K, M)
      component_densities = norm_const * np.exp(-0.5 * quad)

      # Weighted sum over MCMC samples
      return np.dot(component_densities, weights)

  # 3. Evaluate density at the "no-shift" condition Delta = (0, 0)
  D_0 = p_delta(np.array([[0.0, 0.0]]))[0]

  # 4. Construct 2D integration grid
  # Compute combined covariance matrix (MCMC sample covariance + external cov)
  mean_X1 = np.average(X1, axis=0, weights=weights)
  cov_X1 = np.cov(X1, rowvar=False, aweights=weights)

  mean_delta = mu - mean_X1
  total_cov = cov + cov_X1

  std_x = np.sqrt(total_cov[0, 0])
  std_y = np.sqrt(total_cov[1, 1])

  x_range = np.linspace(mean_delta[0] - N_std * std_x, mean_delta[0] + N_std * std_x, N_grid)
  y_range = np.linspace(mean_delta[1] - N_std * std_y, mean_delta[1] + N_std * std_y, N_grid)

  X, Y = np.meshgrid(x_range, y_range)
  grid_pts = np.column_stack([X.ravel(), Y.ravel()])  # Shape (N_grid^2, 2)

  # 5. Evaluate PDF over grid and integrate regions where p(Delta) > D_0
  pdf_values = p_delta(grid_pts)

  dx = x_range[1] - x_range[0]
  dy = y_range[1] - y_range[0]
  dA = dx * dy

  P_compatible = np.sum(pdf_values[pdf_values > D_0]) * dA
  P_compatible = min(max(P_compatible, 0.0), 1.0)

  # 6. Convert inside-volume probability to equivalent standard normal sigma shift
  sigma_tension = np.sqrt(2.0) * scipy.special.erfinv(P_compatible)

  return sigma_tension
  

# All credits go to https://github.com/yabebalFantaye/MCEvidence, though I have re-implemented it in a simplified form
def _estimate_log_evidence(samps, weight, lnp, log_prior, k=2, ndim=None, mask=None, verbose=False):

  from sklearn.neighbors import NearestNeighbors
  from scipy.special import gamma

  S = len(weight)
  SumW = np.sum(weight)

  # Step 1: Whitening
  # Transform to hypercube for using simple euclidean distances later
  # This also ensures the k-NN search is parameter-scale independent
  cov = np.atleast_2d(np.cov(samps))
  evals, evecs = np.linalg.eigh(cov)
  if any(evals<0):
    raise Exception("Issue : covariance of your parameters is not positive definite in evidence computation -- probably you are using very degenerate parameters(?).")
  #evals = np.maximum(evals, 1e-15)
  # The Jacobian accounts for the volume change during whitening, needs to be taken into account for final evidence
  # |J| = sqrt(det(Cov)) = exp(0.5*sum(evals))
  # Apparently the former is somehow more stable against bad covmats (surprisingly?)
  jacobian = np.sqrt(np.linalg.det(cov))
  whitened_samples = (samps.T @ evecs) / np.sqrt(evals)

  # Step 2: k-NN Distance Search
  # k+1 because the point itself is its own 0th neighbor
  nbrs = NearestNeighbors(n_neighbors=k+1, metric='euclidean').fit(whitened_samples)
  distances, _ = nbrs.kneighbors(whitened_samples)

  dk_distances = distances[:, k] # Distance to the k-th neighbor (we don't take multiple k here)

  # Step 3: Calculate Volumes of d-spheres (where d=ndim)
  # V = [pi**(d/2) * R**d] / Gamma(1 + d/2)
  unit_sphere_vol = np.pi ** (ndim/2) / gamma(1 + ndim/2)
  volumes = unit_sphere_vol * np.power(dk_distances, ndim)

  # Step 4: Likelihood Normalization (just for numerical stability of summing exponentials)
  logL = -lnp
  logLmax = np.max(logL)
  fs = logL - logLmax

  # Step 5: Get amax (probability-weighted total volume (main ingredient of evidence))
  dotp = np.dot(volumes/weight, np.exp(fs))
  amax = dotp / (S * k + 1.0)

  # Step 6: Final Log-Evidence
  log_z = np.log(SumW * amax * jacobian) + logLmax - log_prior

  return log_z
