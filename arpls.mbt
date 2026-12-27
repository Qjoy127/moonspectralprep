///|
/// Adaptive reweighted penalized least squares with sample deviation of
/// negative residuals and a bounded logistic update. At least two distinct
/// negative residuals are required for another statistically defined update.
pub fn arpls(
  input : Spectrum,
  options~ : IterationOptions = iteration_options(),
) -> BaselineResult raise SpectralError {
  let (fit, _) = arpls_fit(input, options)
  fit
}

///|
fn arpls_fit(
  input : Spectrum,
  options : IterationOptions,
) -> (BaselineResult, SampleGrid?) raise SpectralError {
  validate_iteration_options(options)
  let y = input.values
  let data = penalty_data(y, precise=input.sample_grid())
  let mut weights = Array::make(y.length(), 1.0)
  for iteration in 1..<=options.max_iterations {
    let (baseline, residual) = data.iteration_fit(weights, options.lambda)
    let update = data.scaled_update.unwrap_or(residual)
    let residual_scale = scaled_rms(update)
    if residual_scale == 0.0 {
      return data.result(baseline, residual, weights, iteration, true, 0.0)
    }
    let negatives = data.negative_samples(update)
    if negatives.length() < 2 {
      return data.result(baseline, residual, weights, iteration, false, 1.0)
    }
    let deviation = sample_deviation(negatives)
    if deviation <= 1.0e-14 * residual_scale {
      return data.result(baseline, residual, weights, iteration, false, 1.0)
    }
    let threshold = 2.0 * deviation - mean(negatives)
    let next = Array::makei(y.length(), fn(i) {
      let exponent = 2.0 * (update[i] - threshold) / deviation
      if exponent >= 40.0 {
        1.0e-8
      } else if exponent <= -40.0 {
        1.0
      } else {
        let weight = 1.0 / (1.0 + @math.exp(exponent))
        if weight < 1.0e-8 {
          1.0e-8
        } else {
          weight
        }
      }
    })
    let change = relative_difference(next, weights)
    let converged = change <= options.tolerance
    if converged || iteration == options.max_iterations {
      return data.result(
        baseline, residual, weights, iteration, converged, change,
      )
    }
    weights = next
  }
  raise Numerical("unreachable arPLS iteration state")
}
