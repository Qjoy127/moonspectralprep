///|
pub(all) struct BatchSummary {
  mean_spectrum : Spectrum
  sample_deviations : Array[Double]
  count : Int32
}

///|
// Inputs have already passed the batch budget and same-axis checks. Add
// one spectrum at a time; never allocate an entire matrix of BigInts.
fn batch_mean(
  batch : Array[Spectrum],
  deviations? : Array[Double],
) -> Spectrum raise SpectralError {
  let n = batch[0].length()
  let sums = Array::make(n, 0N)
  let squares = if deviations is Some(_) { Array::make(n, 0N) } else { [] }
  let mut unit = 0
  let mut divisor = 1N
  for sample in batch {
    let g = sample.sample_grid()
    guard common_divisor(divisor, g.divisor) is Some(next) else {
      return channel_means(batch, deviations?)
    }
    let e = if g.exponent < unit { g.exponent } else { unit }
    let old = (next / divisor) << (unit - e)
    let add = (next / g.divisor) << (g.exponent - e)
    let old_square = old * old
    for i in 0..<n {
      let term = g.values[i] * add
      sums[i] = sums[i] * old + term
      if deviations is Some(_) {
        squares[i] = squares[i] * old_square + term * term
      }
    }
    unit = e
    divisor = next
  }
  let count = BigInt::from_int(batch.length())
  divisor = divisor * count
  let average = Array::make(n, 0.0)
  for i in 0..<n {
    average[i] = grid_value(sums[i], divisor, unit)
    if deviations is Some(out) {
      out[i] = channel_deviation(sums[i], squares[i], count, divisor, unit)
    }
  }
  let result = spectrum(batch[0].axis, average)
  { ..result, precise: Some({ values: sums, divisor, exponent: unit, }), }
}

///|
// Independent grids can overflow the global denominator budget even when
// corresponding channels have small exact fractions. Cancel per sample
// first and accumulate each channel separately, keeping O(n) storage.
// An overflowing channel alone falls back to the stored observations.
fn channel_means(
  batch : Array[Spectrum],
  deviations? : Array[Double],
) -> Spectrum raise SpectralError {
  let n = batch[0].length()
  let sums = Array::make(n, 0N)
  let squares = if deviations is Some(_) { Array::make(n, 0N) } else { [] }
  let denominators = Array::make(n, 1N)
  let mut unit = 0
  for sample in batch {
    let g = sample.sample_grid()
    let e = if g.exponent < unit { g.exponent } else { unit }
    for i in 0..<n {
      let d = denominators[i]
      if d.is_zero() {
        continue
      }
      let v = g.values[i]
      let cancel = grid_gcd(v.abs(), g.divisor)
      let denom = g.divisor / cancel
      guard common_divisor(d, denom) is Some(next) else {
        denominators[i] = 0N
        continue
      }
      let old = (next / d) << (unit - e)
      let term = (v / cancel * (next / denom)) << (g.exponent - e)
      sums[i] = sums[i] * old + term
      if deviations is Some(_) {
        squares[i] = squares[i] * old * old + term * term
      }
      denominators[i] = next
    }
    unit = e
  }
  let count = BigInt::from_int(batch.length())
  let average = Array::make(n, 0.0)
  for i in 0..<n {
    if denominators[i].is_zero() {
      let channel = batch.map(fn(s) { s.values[i] })
      average[i] = mean(channel)
      if deviations is Some(out) {
        out[i] = sample_deviation(channel)
      }
      continue
    }
    let d = denominators[i] * count
    if deviations is Some(out) {
      out[i] = channel_deviation(sums[i], squares[i], count, d, unit)
    }
    let cancel = grid_gcd(sums[i].abs(), d)
    sums[i] = sums[i] / cancel
    denominators[i] = d / cancel
    average[i] = grid_value(sums[i], denominators[i], unit)
  }
  let result = spectrum(batch[0].axis, average)
  result.retain_fractions(sums, denominators, unit)
}

///|
// The mean's denominator includes n. Use exactly the same unrounded
// samples for the sample variance: n*(n*sum(y^2)-sum(y)^2)/(n-1).
// Scale by an even binary exponent before sqrt to avoid both overflow
// and underflow; restore the physical units only at the end.
fn channel_deviation(
  sum : BigInt,
  squares : BigInt,
  n : BigInt,
  denominator : BigInt,
  unit : Int32,
) -> Double raise SpectralError {
  let v = n * squares - sum * sum
  if v.is_zero() {
    return 0.0
  }
  let power = v.bit_length() / 2 - denominator.bit_length()
  let scaled = grid_value(
    n * v,
    (n - 1N) * denominator * denominator,
    -2 * power,
  )
  let (m, e) = binary_parts(scaled.sqrt())
  grid_value(BigInt::from_uint64(m), 1N, e + power + unit)
}

///|
// The arithmetic mean of absorbances corresponds to a geometric mean
// of transmissions. Work in fractions of full scale (possibly mixed
// units). Never average the cached transmissions arithmetically.
fn Spectrum::mean_inverse(
  self : Spectrum,
  batch : Array[Spectrum],
) -> Spectrum raise SpectralError {
  // The mean of affine corrections to a common measurement is an
  // affine correction with the mean gain, including untouched samples.
  // Compare both unrounded grids: equal displayed T is insufficient.
  let anchor = transmission_reference(batch[0])
  if anchor.source.optical is Some(base) &&
    base.from_absorbance &&
    batch.any(s => s.transmission is Some(_)) {
    let t = anchor.source.sample_grid()
    let a = base.input.sample_grid()
    let mut uniform = true
    let mut num = 0N
    let mut den = 1N
    for sample in batch {
      let other = transmission_reference(sample)
      guard other.source.optical is Some(src) &&
        src.from_absorbance &&
        src.percent == base.percent &&
        src.measured == base.measured else {
        return self
      }
      let u = other.source.sample_grid()
      let b = src.input.sample_grid()
      if t.values != u.values ||
        t.exponent != u.exponent ||
        t.divisor != u.divisor ||
        a.values != b.values ||
        a.exponent != b.exponent ||
        a.divisor != b.divisor {
        return self
      }
      guard common_divisor(den, other.divisor) is Some(next) else {
        return self
      }
      num = num * (next / den) + other.factor * (next / other.divisor)
      den = next
      uniform = uniform && other.uniform
    }
    let d = den * BigInt::from_int(batch.length())
    if num.is_zero() {
      return self
    }
    let h = grid_gcd(num.abs(), d)
    return self.reconcile_transmission({
      ..anchor,
      factor: num / h,
      divisor: d / h,
      uniform,
    })
  }
  guard batch[0].optical is Some(first) else { return self }
  // Averaging repeated copies is the identity in either direction. Check
  // exact grids, not rounded doubles, before reusing an inverse.
  let initial = first.input.sample_grid()
  let mut identical = true
  let mut bounded = true
  let products = Array::make(self.length(), 1N)
  let mut scale = 1N
  for sample in batch {
    guard sample.optical is Some(src) &&
      src.from_absorbance == first.from_absorbance else {
      return self
    }
    if identical {
      let g = src.input.sample_grid()
      identical = first.percent == src.percent &&
        initial.exponent == g.exponent &&
        initial.divisor == g.divisor &&
        initial.values == g.values
    }
    if first.from_absorbance || !bounded {
      continue
    }
    let unit = if src.percent { 100.0 } else { 1.0 }
    // A negative residual is allowed before averaging. Check the
    // physical domain on the mean, not on every member of the batch.
    let (t, full) = optical_grid(src.input, unit, residuals=true)
    let mut common = full
    for v in t {
      common = optical_gcd(common, v)
    }
    let factor = full / common
    if scale.bit_length() + factor.bit_length() > 4097 {
      bounded = false
      continue
    }
    scale = scale * factor
    for i in 0..<products.length() {
      let value = products[i] * (t[i] / common)
      products[i] = if value.bit_length() > 4096 { 0N } else { value }
    }
  }
  if identical {
    return { ..self, optical: Some(first), calibration: batch[0].calibration, }
  }
  if first.from_absorbance || !bounded || scale.bit_length() > 4096 {
    return self
  }
  self.root_inverse(products, scale, batch.length(), first.percent)
}

///|
/// Stable per-channel statistics on an exactly common axis.
pub fn summarize_batch(
  batch : Array[Spectrum],
) -> BatchSummary raise SpectralError {
  if batch.length() < 2 || batch.length() > 256 {
    raise Budget("summary needs 2..256 spectra")
  }
  let n = batch[0].length()
  if n * batch.length() > 1048576 {
    raise Budget("summary exceeds sample budget")
  }
  for input in batch {
    require_same_axis(batch[0], input, 0.0)
  }
  let deviations = Array::make(n, 0.0)
  let average = batch_mean(batch, deviations~).mean_inverse(batch)
  {
    mean_spectrum: average,
    sample_deviations: deviations,
    count: batch.length(),
  }
}

///|
pub(all) enum ScatterOutcome {
  Corrected(Int32, ScatterResult)
  Rejected(Int32, String)
}

///|
fn error_message(error : SpectralError) -> String {
  match error {
    Invalid(message) => "invalid: " + message
    Numerical(message) => "numerical: " + message
    Budget(message) => "budget: " + message
  }
}

///|
/// Transform independently against one frozen model; keep every input index.
/// A bad sample is reported, never silently removed or used to refit the model.
pub fn scatter_batch(
  model : ScatterModel,
  inputs : Array[Spectrum],
) -> Array[ScatterOutcome] raise SpectralError {
  if inputs.length() < 1 || inputs.length() > 256 {
    raise Budget("batch needs 1..256 spectra")
  }
  let mut samples = 0
  for input in inputs {
    samples = samples + input.length()
  }
  if samples > 1048576 {
    raise Budget("batch exceeds sample budget")
  }
  let outcomes : Array[ScatterOutcome] = []
  for i in 0..<inputs.length() {
    let outcome = Corrected(i, model.transform(inputs[i])) catch {
      error => Rejected(i, error_message(error))
    }
    outcomes.push(outcome)
  }
  outcomes
}

///|
/// Resample multiple measured spectra onto one owned common axis.
/// Any out-of-domain input fails the operation; no partial batch escapes.
pub fn align_batch(
  inputs : Array[Spectrum],
  axis : Array[Double],
) -> Array[Spectrum] raise SpectralError {
  if inputs.length() < 1 || inputs.length() > 256 {
    raise Budget("alignment needs 1..256 spectra")
  }
  if axis.length() > 65536 || axis.length() * inputs.length() > 1048576 {
    raise Budget("aligned batch exceeds sample budget")
  }
  let mut samples = 0
  for input in inputs {
    samples = samples + input.length()
    if samples > 1048576 {
      raise Budget("alignment inputs exceed sample budget")
    }
  }
  let output : Array[Spectrum] = []
  for input in inputs {
    output.push(resample(input, axis))
  }
  output
}
