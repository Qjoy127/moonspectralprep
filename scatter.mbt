///|
/// Frozen training reference. Neither transform nor public access mutates it.
pub struct ScatterModel {
  reference : Spectrum
  reference_mean : Double
  priv reference_scale : Double
  priv scaled_energy : Double
}

///|
pub(all) struct ScatterResult {
  spectrum : Spectrum
  intercept : Double
  slope : Double
  residual_rms : Double
}

///|
fn require_same_axis(
  left : Spectrum,
  right : Spectrum,
  tolerance : Double,
) -> Unit raise SpectralError {
  finite(tolerance, "axis tolerance")
  if tolerance < 0.0 || tolerance > 1.0e-3 {
    raise Invalid("axis tolerance outside [0,1e-3]")
  }
  if left.length() != right.length() {
    raise Invalid("spectral lengths differ")
  }
  for i in 0..<left.length() {
    let scale = 1.0 + left.axis[i].abs()
    if (left.axis[i] - right.axis[i]).abs() > tolerance * scale {
      raise Invalid("axes differ; align spectra before scatter correction")
    }
  }
}

///|
/// Construct a model from an explicitly supplied reference spectrum.
pub fn scatter_reference(
  reference : Spectrum,
) -> ScatterModel raise SpectralError {
  let center = mean(reference.values)
  let scale = sample_deviation(reference.values)
  if scale <= 1.0e-14 * root_mean_square(reference.values) {
    raise Numerical("scatter reference must be nonconstant")
  }
  let offset = centering_error(reference.values, center)
  let mut energy = 0.0
  for v in reference.values {
    let delta = (v - center - offset) / scale
    energy = energy + delta * delta
  }
  {
    reference: spectrum(reference.axis, reference.values),
    reference_mean: center,
    reference_scale: scale,
    scaled_energy: checked_result(energy, "scaled reference energy"),
  }
}

///|
/// Fit a mean reference using training data only, on an exactly common axis.
/// At most 256 spectra and 1,048,576 total samples are accepted per fit.
pub fn fit_scatter(
  training : Array[Spectrum],
) -> ScatterModel raise SpectralError {
  if training.length() < 1 || training.length() > 256 {
    raise Budget("training batch must contain 1..256 spectra")
  }
  let n = training[0].length()
  if n * training.length() > 1048576 {
    raise Budget("training batch exceeds sample budget")
  }
  for item in training {
    require_same_axis(training[0], item, 0.0)
  }
  let average = Array::make(n, 0.0)
  let channel = Array::make(training.length(), 0.0)
  for i in 0..<n {
    for k in 0..<training.length() {
      channel[k] = training[k].values[i]
    }
    average[i] = mean(channel)
  }
  scatter_reference(spectrum(training[0].axis, average))
}

///|
pub fn ScatterModel::reference(
  self : ScatterModel,
) -> Spectrum raise SpectralError {
  spectrum(self.reference.axis, self.reference.values)
}

///|
/// Regress sample = intercept + slope*reference, then return
/// (sample-intercept)/slope. Negative or almost-zero physical slopes fail.
pub fn ScatterModel::transform(
  self : ScatterModel,
  input : Spectrum,
  axis_tolerance~ : Double = 0.0,
) -> ScatterResult raise SpectralError {
  require_same_axis(self.reference, input, axis_tolerance)
  let center = mean(input.values)
  let offset = centering_error(input.values, center)
  let ref_offset = centering_error(self.reference.values, self.reference_mean)
  let mut mass = 0.0
  let mut covariance = 0.0
  let mut correction = 0.0
  for i in 0..<input.length() {
    let product = (self.reference.values[i] - self.reference_mean - ref_offset) /
      self.reference_scale *
      (input.values[i] - center - offset)
    mass = mass + product.abs()
    let adjusted = product - correction
    let next = covariance + adjusted
    correction = next - covariance - adjusted
    covariance = next
  }
  // A compensated sum cannot recover the rounding lost while centering,
  // scaling and multiplying each term. Reject unresolved cancellation
  // *before* undoing the scale, which can turn a few ulps into a valid slope.
  if covariance <= 16.0 * 2.220446049250313e-16 * mass {
    raise Numerical("scatter covariance must be reliably positive")
  }
  let slope = checked_result(
    covariance / self.scaled_energy / self.reference_scale,
    "scatter slope",
  )
  if slope < 1.0e-12 || slope > 1.0e12 {
    raise Numerical("scatter slope must lie in [1e-12,1e12]")
  }
  let intercept = checked_result(
    center - slope * self.reference_mean + (offset - slope * ref_offset),
    "scatter intercept",
  )
  let output = Array::make(input.length(), 0.0)
  let residual = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    output[i] = checked_result(
      self.reference_mean +
      (ref_offset + (input.values[i] - center - offset) / slope),
      "scatter correction",
    )
    residual[i] = input.values[i] -
      center -
      offset -
      slope * (self.reference.values[i] - self.reference_mean - ref_offset)
  }
  {
    spectrum: spectrum(input.axis, output),
    intercept,
    slope,
    residual_rms: scaled_rms(residual),
  }
}
