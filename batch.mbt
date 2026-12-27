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
// A calibrated row is a log of a *measured* fraction plus an exact
// offset. Combine commensurate path lengths as signed powers before
// taking any logs. Equal products must remain equal even when the two
// spectra were measured on different grids. Never reconstruct a hidden
// weak absorption from a synthesized transmission.
fn calibrated_coadd(batch : Array[Spectrum]) -> Spectrum? raise SpectralError {
  let maps : Array[OpticalCalibration] = []
  let mut unit = 1N
  for row in batch {
    guard row.measured_calibration() is Some(c) else { return None }
    guard common_divisor(unit, c.divisor) is Some(next) else { return None }
    unit = next
    maps.push(c)
  }
  let first = maps[0]
  let source = first.reference.sample_grid()
  if maps.all(c => {
      let g = c.reference.sample_grid()
      c.slope == first.slope &&
      c.shift == first.shift &&
      c.divisor == first.divisor &&
      c.percent == first.percent &&
      g.exponent == source.exponent &&
      g.divisor == source.divisor &&
      g.values == source.values
    }) {
    return Some(batch[0])
  }
  let mut gain = 0N
  let mut shift = 0N
  for c in maps {
    let factor = unit / c.divisor
    gain = grid_gcd(gain, c.slope.abs() * factor)
    shift = shift + c.shift * factor
  }
  if gain.is_zero() {
    return None
  }
  let n = batch[0].length()
  let values = Array::make(n, 1N)
  let denominators = Array::make(n, 1N)
  for c in maps {
    let power = c.slope.abs() * (unit / c.divisor) / gain
    if power > 4096N {
      return None
    }
    let (t, full) = optical_grid(
      c.reference,
      if c.percent {
        100.0
      } else {
        1.0
      },
    ) catch {
      _ => return None
    }
    for i in 0..<n {
      let reduce = optical_gcd(t[i], full)
      let (a, b) = if c.slope < 0N {
        (full / reduce, t[i] / reduce)
      } else {
        (t[i] / reduce, full / reduce)
      }
      if a.bit_length() * power.to_int() > 4096 ||
        b.bit_length() * power.to_int() > 4096 {
        return None
      }
      let top = values[i] * a.pow(power)
      let bottom = denominators[i] * b.pow(power)
      let g = optical_gcd(top, bottom)
      values[i] = top / g
      denominators[i] = bottom / g
      if values[i].bit_length() > 4096 || denominators[i].bit_length() > 4096 {
        return None
      }
    }
  }
  let mut full = 1N
  for den in denominators {
    guard common_divisor(full, den) is Some(next) else { return None }
    full = next
  }
  let mut bits = full.bit_length()
  for i in 0..<n {
    values[i] = values[i] * (full / denominators[i])
    if values[i].bit_length() > bits {
      bits = values[i].bit_length()
    }
  }
  if bits > 4096 {
    return None
  }
  let divisor = unit * BigInt::from_int(batch.length())
  let base = product_absorbance(batch[0].axis, values, full, 1)
  let factor = grid_gcd(grid_gcd(gain, shift.abs()), divisor)
  let mean = base.map_sections(
    gain / factor,
    0,
    shift / factor,
    0,
    divisor / factor,
  )
  // Fold a decimal correction into the same root, not two rounded
  // radicals. For large or incommensurate exponents retain the corrected
  // mean and let the ordinary inverse path handle the conversion.
  let h = grid_gcd(gain, divisor)
  let power = gain / h
  let degree = divisor / h
  if degree <= 1024N && power <= 4096N && bits * power.to_int() <= 4096 {
    let exact = (shift % h).is_zero() &&
      shift.abs() / h <= 1024N &&
      bits * power.to_int() + 4 * (shift.abs() / h).to_int() <= 4096
    let offset = if exact { None } else { Some((shift, divisor)) }
    let ten = if exact { 10N.pow(shift.abs() / h) } else { 1N }
    for i in 0..<n {
      values[i] = values[i].pow(power) * (if shift < 0N { ten } else { 1N })
    }
    full = full.pow(power) * (if shift > 0N { ten } else { 1N })
    return Some(
      mean.root_inverse(values, full, degree.to_int(), maps[0].percent, offset?),
    )
  }
  Some(mean)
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
  for sample in batch {
    let anchor = transmission_reference(sample)
    if anchor.source.optical is Some(base) && base.from_absorbance {
      return self.mean_transmission(batch, anchor, base)
    }
  }
  guard batch[0].optical is Some(first) else { return self }
  // Averaging repeated copies is the identity in either direction. Check
  // exact grids, not rounded doubles, before reusing an inverse.
  let initial = first.input.sample_grid()
  let mut identical = true
  let mut measured = true
  let mut bounded = true
  let products = Array::make(self.length(), 1N)
  let mut scale = 1N
  for sample in batch {
    guard sample.optical is Some(src) &&
      src.from_absorbance == first.from_absorbance else {
      return self
    }
    measured = measured && src.measured && !src.incomplete()
    if identical {
      let g = src.input.sample_grid()
      identical = first.percent == src.percent &&
        initial.exponent == g.exponent &&
        initial.divisor == g.divisor &&
        initial.values == g.values
    }
    if !bounded {
      continue
    }
    let unit = if src.percent { 100.0 } else { 1.0 }
    // A negative residual is allowed before averaging. Check the
    // physical domain on the mean, not on every member of the batch.
    let (t, full) = optical_grid(
      src.input,
      unit,
      residuals=true,
      measured=src.measured,
    )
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
  if !bounded || scale.bit_length() > 4096 {
    return self
  }
  // Never reconstruct an arbitrary input absorbance from its rounded
  // transmission. Only actual measurements define the logarithm here.
  let average = if measured && products.all(v => v > 0N) {
    product_absorbance(self.axis, products, scale, batch.length())
  } else {
    self
  }
  average.root_inverse(products, scale, batch.length(), first.percent)
}

///|
// Compare values in common physical units, including any difference in
// grid resolution. A fraction and a percentage can represent the same T.
fn SampleGrid::same_scaled(
  self : SampleGrid,
  other : SampleGrid,
  num : BigInt,
  den : BigInt,
) -> Bool {
  let e = if self.exponent < other.exponent {
    self.exponent
  } else {
    other.exponent
  }
  let left = (other.divisor * num) << (self.exponent - e)
  let right = (self.divisor * den) << (other.exponent - e)
  if left == right {
    return self.values == other.values
  }
  for i, v in self.values {
    if v * left != other.values[i] * right {
      return false
    }
  }
  true
}

///|
fn Spectrum::mean_transmission(
  self : Spectrum,
  batch : Array[Spectrum],
  anchor : TransmissionReference,
  base : OpticalSource,
) -> Spectrum raise SpectralError {
  let t = anchor.source.sample_grid()
  let a = base.input.sample_grid()
  let mut uniform = true
  let mut num = 0N
  let mut den = 1N
  for sample in batch {
    let other = transmission_reference(sample)
    guard other.source.optical is Some(src) else {
      // A flat dark scan is a zero-gain row. Its offset is already in
      // the actual mean. Never infer constancy from displayed samples.
      let dark = sample.sample_grid().values
      if dark.all(v => v == dark[0]) {
        continue
      }
      return self
    }
    guard src.from_absorbance && src.measured == base.measured else {
      return self
    }
    let top = if src.percent && !base.percent { 100N } else { 1N }
    let bottom = if base.percent && !src.percent { 100N } else { 1N }
    if !t.same_scaled(other.source.sample_grid(), top, bottom) ||
      !a.same_scaled(src.input.sample_grid(), 1N, 1N) {
      return self
    }
    let d = other.divisor * bottom
    guard common_divisor(den, d) is Some(next) else { return self }
    num = num * (next / den) + top * other.factor * (next / d)
    den = next
    uniform = uniform && other.uniform
  }
  if num.is_zero() {
    return self
  }
  let d = den * BigInt::from_int(batch.length())
  let h = grid_gcd(num.abs(), d)
  self.reconcile_transmission({
    ..anchor,
    factor: num / h,
    divisor: d / h,
    uniform,
  })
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
  let raw = batch_mean(batch, deviations~)
  let average = if batch.any(row => row.calibration is Some(_)) &&
    calibrated_coadd(batch) is Some(corrected) {
    corrected
  } else {
    raw.mean_inverse(batch)
  }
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
