///|
fn validate_weight(weight : Double) -> Unit raise SpectralError {
  finite(weight, "weight")
  if weight < 1.0e-8 || weight > 1.0e8 {
    raise Invalid("weights must lie in [1e-8,1e8]")
  }
}

///|
/// Solve (W + lambda D2' D2) z = W y using a banded factorization.
/// The penalty is in sample-index coordinates; use a common uniform axis for
/// physically comparable fits. Positive weights keep the system definite.
pub fn whittaker(
  values : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Array[Double] raise SpectralError {
  let (baseline, _, _) = whittaker_fit(values, weights, lambda)
  baseline
}

///|
// Determine the residual before restoring the offset. Subtracting large
// reconstructed values would lose the signal used to update the weights.
fn whittaker_fit(
  values : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> (Array[Double], Array[Double], Double) raise SpectralError {
  validate_values(values, 3)
  validate_iteration_options(iteration_options(lambda~))
  let n = values.length()
  if weights.length() != n {
    raise Invalid("weights length differs")
  }
  // D2 annihilates an affine trend in sample index. Solve only for the
  // departure from that trend, not for the (possibly huge) DC component.
  let slope = (values[n - 1] - values[0]) / (n - 1).to_double()
  let trend = Array::makei(n, fn(i) { values[0] + slope * i.to_double() })
  trend[n - 1] = values[n - 1]
  let mut scale = 0.0
  let mut min_weight = weights[0]
  for i in 0..<n {
    validate_weight(weights[i])
    if weights[i] < min_weight {
      min_weight = weights[i]
    }
    let delta = (values[i] - trend[i]).abs()
    if delta > scale {
      scale = delta
    }
  }
  if scale == 0.0 {
    return (values.copy(), Array::make(n, 0.0), 0.0)
  }
  let rhs = Array::makei(n, fn(i) { (values[i] - trend[i]) / scale })
  // Avoid losing the data term when a large penalty dominates W. The QR
  // path works on the square-root system rather than its normal equations.
  let result = if lambda > 1.0e6 * min_weight {
    whittaker_qr(rhs, weights, lambda)
  } else {
    whittaker_cholesky(rhs, weights, lambda)
  }
  for i in 0..<n {
    let fit = scale * result[i]
    result[i] = checked_result(trend[i] + fit, "restored baseline")
    rhs[i] = checked_result(values[i] - trend[i] - fit, "baseline residual")
  }
  (result, rhs, scale)
}

///|
fn whittaker_cholesky(
  rhs : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Array[Double] raise SpectralError {
  let n = rhs.length()
  let diagonal = Array::make(n, 0.0)
  let first = Array::make(n - 1, 0.0)
  let second = Array::make(n - 2, 0.0)
  for i in 0..<n {
    diagonal[i] = weights[i]
    rhs[i] = rhs[i] * weights[i]
  }
  // Assemble each [1,-2,1] outer product, including short-array boundaries.
  for i in 0..<(n - 2) {
    diagonal[i] = diagonal[i] + lambda
    diagonal[i + 1] = diagonal[i + 1] + 4.0 * lambda
    diagonal[i + 2] = diagonal[i + 2] + lambda
    first[i] = first[i] - 2.0 * lambda
    first[i + 1] = first[i + 1] - 2.0 * lambda
    second[i] = second[i] + lambda
  }
  let pivot = Array::make(n, 0.0)
  let lower_one = Array::make(n, 0.0)
  let lower_two = Array::make(n, 0.0)
  for i in 0..<n {
    if i >= 2 {
      lower_two[i] = second[i - 2] / pivot[i - 2]
    }
    if i >= 1 {
      lower_one[i] = (first[i - 1] - lower_two[i] * lower_one[i - 1]) /
        pivot[i - 1]
    }
    let d = diagonal[i] -
      lower_one[i] * lower_one[i] -
      lower_two[i] * lower_two[i]
    if d <= 0.0 || d.is_nan() || d.is_inf() {
      raise Numerical(
        "Whittaker factorization lost positive definiteness; reduce lambda or weight contrast",
      )
    }
    pivot[i] = d.sqrt()
  }
  let forward = Array::make(n, 0.0)
  for i in 0..<n {
    let mut value = rhs[i]
    if i >= 1 {
      value = value - lower_one[i] * forward[i - 1]
    }
    if i >= 2 {
      value = value - lower_two[i] * forward[i - 2]
    }
    forward[i] = checked_result(value / pivot[i], "forward substitution")
  }
  let result = Array::make(n, 0.0)
  for k in 0..<n {
    let i = n - k - 1
    let mut value = forward[i]
    if i + 1 < n {
      value = value - lower_one[i + 1] * result[i + 1]
    }
    if i + 2 < n {
      value = value - lower_two[i + 2] * result[i + 2]
    }
    result[i] = checked_result(value / pivot[i], "back substitution")
  }
  result
}

///|
// Factor [sqrt(W); sqrt(lambda)*D2] using three Givens rotations per
// added row. Earlier rows end at i+1, so no fill occurs outside this band.
fn whittaker_qr(
  rhs : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Array[Double] raise SpectralError {
  let n = rhs.length()
  let diagonal = weights.map(fn(w) { w.sqrt() })
  let first = Array::make(n - 1, 0.0)
  let second = Array::make(n - 2, 0.0)
  let penalty = lambda.sqrt()
  for i in 0..<n {
    rhs[i] = rhs[i] * diagonal[i]
  }
  let row = Array::make(3, 0.0)
  for i in 0..<(n - 2) {
    row[0] = penalty
    row[1] = -2.0 * penalty
    row[2] = penalty
    let mut target = 0.0
    for k in 0..<3 {
      let j = i + k
      let norm = (diagonal[j] * diagonal[j] + row[k] * row[k]).sqrt()
      let c = diagonal[j] / norm
      let s = row[k] / norm
      diagonal[j] = norm
      if k < 2 {
        let old = first[j]
        first[j] = c * old + s * row[k + 1]
        row[k + 1] = c * row[k + 1] - s * old
      }
      if k == 0 {
        second[j] = s * row[2]
        row[2] = c * row[2]
      }
      let old = rhs[j]
      rhs[j] = c * old + s * target
      target = c * target - s * old
    }
  }
  let result = Array::make(n, 0.0)
  for k in 0..<n {
    let i = n - 1 - k
    let mut value = rhs[i]
    if i + 1 < n {
      value = value - first[i] * result[i + 1]
    }
    if i + 2 < n {
      value = value - second[i] * result[i + 2]
    }
    result[i] = checked_result(value / diagonal[i], "Whittaker QR substitution")
  }
  result
}

///|
/// Evaluate the objective independently from the matrix factorization.
pub fn whittaker_objective(
  values : Array[Double],
  baseline : Array[Double],
  weights : Array[Double],
  lambda : Double,
) -> Double raise SpectralError {
  validate_values(values, 3)
  validate_values(baseline, 3)
  validate_iteration_options(iteration_options(lambda~))
  if baseline.length() != values.length() || weights.length() != values.length() {
    raise Invalid("objective lengths differ")
  }
  let mut objective = 0.0
  for i in 0..<values.length() {
    validate_weight(weights[i])
    let residual = values[i] - baseline[i]
    objective = objective + weights[i] * residual * residual
    if i >= 2 {
      let curvature = baseline[i] - 2.0 * baseline[i - 1] + baseline[i - 2]
      objective = objective + lambda * curvature * curvature
    }
  }
  checked_result(objective, "objective")
}
