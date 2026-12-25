///|
/// Frozen training reference. Neither transform nor public access mutates it.
pub struct ScatterModel {
  reference : Spectrum
  reference_mean : Double
  priv exponent : Int32
  priv total : BigInt
  priv squares : BigInt
  priv variance : BigInt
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
  let exponent = grid_exponent(reference.values)
  let n = BigInt::from_int(reference.length())
  let mut total = 0N
  let mut squares = 0N
  for v in reference.values {
    let x = grid_integer(v, exponent)
    total = total + x
    squares = squares + x * x
  }
  // Compare before rounding the deviation or RMS to subnormal units.
  let variance = n * squares - total * total
  if variance * 10000000000000000000000000000N <= (n - 1N) * squares {
    raise Numerical("scatter reference must be nonconstant")
  }
  {
    reference: spectrum(reference.axis, reference.values),
    reference_mean: grid_value(total, n, exponent),
    exponent,
    total,
    squares,
    variance,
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
  // Center both series in integer units of their own grid. Keep the
  // common denominator until slope, intercept and each output are rounded.
  let e = grid_exponent(input.values)
  let n = BigInt::from_int(input.length())
  let mut total = 0N
  let mut cross = 0N
  for i in 0..<input.length() {
    let y = grid_integer(input.values[i], e)
    total = total + y
    cross = cross + y * grid_integer(self.reference.values[i], self.exponent)
  }
  let covariance = n * cross - self.total * total
  let mut mass = 0N
  for i in 0..<input.length() {
    let dx = n * grid_integer(self.reference.values[i], self.exponent) -
      self.total
    let dy = n * grid_integer(input.values[i], e) - total
    mass = mass + (dx * dy).abs()
  }
  // Preserve the 16-epsilon relative cutoff for near-orthogonal inputs.
  if covariance <= 0N || (n * covariance) << 48 <= mass {
    raise Numerical("scatter covariance must be reliably positive")
  }
  let slope = grid_value(covariance, self.variance, e - self.exponent)
  if slope < 1.0e-12 || slope > 1.0e12 {
    raise Numerical("scatter slope must lie in [1e-12,1e12]")
  }
  let offset = total * self.squares - self.total * cross
  let intercept = grid_value(offset, self.variance, e)
  let output = Array::make(input.length(), 0.0)
  let residual = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let adjusted = grid_integer(input.values[i], e) * self.variance - offset
    let x = grid_integer(self.reference.values[i], self.exponent)
    output[i] = grid_value(adjusted, covariance, self.exponent)
    residual[i] = grid_value(adjusted - x * covariance, self.variance, e)
  }
  {
    spectrum: spectrum(input.axis, output),
    intercept,
    slope,
    residual_rms: scaled_rms(residual),
  }
}
