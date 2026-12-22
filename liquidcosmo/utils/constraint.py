import numpy as np

def _upper_limit(folder, parname, alpha):
  # By default, this computes a given quantile
  mask = folder.range_mask(parname)
  Nmask = np.count_nonzero(mask)
  if parname in folder._confinfo and Nmask == folder._confinfo[parname]['Nmask']:
    samples = folder[parname][mask]
    idxs = folder._confinfo[parname]['idxs']
    wfracs = folder._confinfo[parname]['wfracs']
  else:
    samples = folder[parname][mask]
    idxs = np.argsort(samples)
    sorted_weights = folder['N'][mask][idxs]
    wfracs = np.cumsum(sorted_weights/np.sum(sorted_weights))
    folder._confinfo[parname] = {'wfracs': wfracs, 'idxs':idxs, 'Nmask':Nmask}
  idx = np.searchsorted(wfracs, alpha)
  return samples[idxs[idx]]

def _HDI_credible(pdf_func, samples, weights, p = 0.95, lower = None, upper = None, grid_size=500):

  # 1. Define the grid using weighted quantiles and a multiple of the IQR
  def weighted_quantile(v, w, q):
      s = np.argsort(v)
      return np.interp(q, np.cumsum(w[s])/np.sum(w), v[s])

  # We use the 4*IQR logic to bound our grid
  q1, q3 = weighted_quantile(samples, weights, 0.25), weighted_quantile(samples, weights, 0.75)
  iqr = q3 - q1

  # Define a generous but bounded range
  # Ensure we don't go outside the actual sample min/max significantly
  lower_min = max(np.min(samples), lower) if lower is not None else np.min(samples)
  upper_max = min(np.max(samples), upper) if upper is not None else np.max(samples)
  g_min = max(lower_min, q1 - 4 * iqr)
  g_max = min(upper_max, q3 + 4 * iqr)

  x = np.linspace(g_min, g_max, grid_size)
  y = pdf_func(x)
  dx = x[1] - x[0]

  # 2. Sort densities to find the threshold
  idx_sort = np.argsort(y)[::-1]
  y_sorted = y[idx_sort]

  # 3. Cumulative Integration
  # We calculate the mass contributed by each grid cell, starting from the peaks
  cum_mass = np.cumsum(y_sorted) * dx

  # 4. Find the threshold y*
  try:
      # Find where we first cross the target mass
      threshold_idx = np.where(cum_mass >= p)[0][0]
      y_star = y_sorted[threshold_idx]
  except IndexError:
      raise ValueError("Could not compute HDI on this posterior. Please check manually!")

  # 5. Extract contiguous intervals where p(x) >= y*
  indices = np.where(y >= y_star)[0]
  intervals = []
  if len(indices) > 0:
      gaps = np.where(np.diff(indices) > 1)[0]
      starts = np.insert(indices[gaps + 1], 0, indices[0])
      ends = np.append(indices[gaps], indices[-1])

      for s, e in zip(starts, ends):
          intervals.append((x[s], x[e]))

  return intervals

def _credible(folder,parname,p=None,sigma=None,twoside=False,upper=True, logic="ETI", getdist=None):
  # By default, this computes the ETI (equal-tailed-interval)
  if sigma is not None:
    from scipy.special import erf
    if p is not None:
      raise ValueError("Cannot pass both a probability 'p' and a sigma deviation 'sigma'.")
    return _credible(folder, parname,p=erf(sigma/np.sqrt(2)),twoside=twoside,upper=upper, logic=logic, getdist=getdist)
  elif p is None:
    raise ValueError("You have to pass either a probability 'p' or a sigma deviation 'sigma'.")
  if p<0 or p>1:
    raise ValueError("Cannot pass {} (p={})".format(("p<0" if p<0 else "p>1"),p))
  if logic.upper() not in ["ETI","HPI","HDI"]:
    raise ValueError("For this function, logic='ETI' or logic='HPI', no other allowed. You passed {}".format(logic.upper()))
  if logic.upper() == 'HPI' or logic.upper()=='HDI':
    if getdist is not None:
      gd_par = getdist.paramNames.parWithName(parname)
      pdf_func = getdist.get1DDensity(gd_par.name)
    else:
      from scipy.stats import gaussian_kde
      pdf_func = gaussian_kde(folder[parname], weights=folder['N'])
    lower, upper = folder.get_range(parname)
    hdi_cred_intervals = _HDI_credible(pdf_func, folder[parname], folder['N'], p, lower, upper)
    if len(hdi_cred_intervals)>1:
      raise ValueError("Multimodal posterior for parameter '{}', HDI credible interval failed :: These are the determined (non-joint) intervals: {}".format(parname, hdi_cred_intervals))
    if not twoside and upper:
      return hdi_cred_intervals[0][0]
    elif not twoside and not upper:
      return hdi_cred_intervals[0][1]
    else:
      return hdi_cred_intervals[0]
  if twoside:
    return [_upper_limit(folder, parname,alpha=(1.-p)/2.),_upper_limit(folder, parname,alpha=1.-(1.-p)/2.)]
  elif not upper:
    alph = 1-p
  else:
    alph = p
  return _upper_limit(folder, parname,alpha=alph)
