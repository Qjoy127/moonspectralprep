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
    raise Numerical(
      "constant or near-constant scatter reference (sample deviation <= 1e-14 times RMS)",
    )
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
  // Freeze the same channel means that summarize_batch reports.
  scatter_reference(batch_mean(training))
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
  let model = input.shape()
  // A newly recognized line can have a different denominator from the
  // observed samples. Regress in the units used by the subsequent map.
  let projected = { ..input, projection: model, }
  let grid = projected.sample_grid()
  let (samples, denom, e) = (grid.values, grid.divisor, grid.exponent)
  let variance = self.variance * denom
  let n = BigInt::from_int(input.length())
  let mut total = 0N
  let mut cross = 0N
  for i in 0..<input.length() {
    let y = samples[i]
    total = total + y
    cross = cross + y * grid_integer(self.reference.values[i], self.exponent)
  }
  let covariance = n * cross - self.total * total
  let mut mass = 0N
  let mut reference_mass = 0N
  for i in 0..<input.length() {
    let x = grid_integer(self.reference.values[i], self.exponent)
    let dx = n * x - self.total
    let dy = n * samples[i] - total
    mass = mass + (dx * dy).abs()
    reference_mass = reference_mass + (x * dy).abs()
  }
  // A frozen training mean is stored as binary64, including after replay.
  // C = sum(x_i * dy_i). A channel rounded at a large DC offset can
  // dominate C even if the centered products appear well conditioned.
  // Bound that contribution separately from the centered cancellation test.
  if covariance <= 0N ||
    (n * covariance) << 48 <= mass ||
    covariance << 53 <= reference_mass {
    raise Numerical("scatter covariance must be reliably positive")
  }
  // A frozen reference holds binary64 measurements, not the hidden
  // decimal grid of a transmission curve. When the measured vectors
  // are exactly proportional, comparing just one unrounded side would
  // introduce a fictitious dark offset. Certify every cross-product.
  if input.optical is Some(origin) &&
    origin.from_absorbance &&
    input.values[0] > 0.0 &&
    self.reference.values[0] > 0.0 {
    let ye = grid_exponent(input.values)
    let first = grid_integer(input.values[0], ye)
    let ref0 = grid_integer(self.reference.values[0], self.exponent)
    let mut proportional = true
    for i in 1..<input.length() {
      if grid_integer(input.values[i], ye) * ref0 !=
        grid_integer(self.reference.values[i], self.exponent) * first {
        proportional = false
        break
      }
    }
    if proportional {
      let slope = grid_value(first, ref0, ye - self.exponent)
      if slope < 1.0e-12 || slope > 1.0e12 {
        raise Numerical("scatter slope must lie in [1e-12,1e12]")
      }
      let corrected = input.map_sections(ref0, self.exponent - ye, 0N, 0, first)
      return {
        spectrum: corrected.after_transmission_gain(input),
        slope,
        intercept: 0.0,
        residual_rms: 0.0,
      }
    }
  }
  let slope = grid_value(covariance, variance, e - self.exponent)
  if slope < 1.0e-12 || slope > 1.0e12 {
    raise Numerical("scatter slope must lie in [1e-12,1e12]")
  }
  let offset = total * self.squares - self.total * cross
  let intercept = grid_value(offset, variance, e)
  let output = Array::make(input.length(), 0.0)
  let residual = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let adjusted = samples[i] * self.variance - offset
    let x = grid_integer(self.reference.values[i], self.exponent)
    output[i] = grid_value(adjusted, covariance, self.exponent)
    residual[i] = grid_value(adjusted - x * covariance, variance, e)
  }
  let result = spectrum(input.axis, output)
  let corrected = match model {
    Some(p) if output.any(fn(v) { v != output[0] }) => {
      let projection = p.mapped(
        self.variance,
        -offset,
        covariance,
        self.exponent,
      )
      { ..result, projection: Some(projection), }
    }
    None if input.lines.is_empty() => {
      // The grid denominator already cancels in the fitted correction.
      // Do not multiply it back into every subsequent MSC application.
      let precise : SampleGrid = {
        values: samples.map(fn(y) { y * self.variance - offset }),
        exponent: self.exponent,
        divisor: covariance,
      }
      { ..result, precise: Some(precise), }
    }
    None =>
      input.map_sections(
        variance,
        self.exponent - e,
        -offset,
        self.exponent,
        covariance,
      )
    _ => result
  }
  // Test the exact numerator: a rounded zero can hide a dark offset.
  let spectrum = if offset.is_zero() {
    corrected.after_transmission_gain(input)
  } else {
    corrected
  }
  { spectrum, intercept, slope, residual_rms: scaled_rms(residual), }
}
