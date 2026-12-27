///|
// An affine operation on intensities also acts on every certified straight
// interval. Apply (value * factor * 2^fe + shift * 2^se) / divisor without
// fitting a new line through already rounded values. For arbitrary samples
// the exact same map acts on the whole response grid.
fn Spectrum::map_sections(
  self : Spectrum,
  factor : BigInt,
  fe : Int32,
  shift : BigInt,
  se : Int32,
  divisor : BigInt,
) -> Spectrum raise SpectralError {
  let raw = self.sample_grid()
  let product = raw.exponent + fe
  let e = if shift.is_zero() || product < se { product } else { se }
  let offset = if shift.is_zero() {
    0N
  } else {
    (shift * raw.divisor) << (se - e)
  }
  let multiplier = factor << (product - e)
  let grid : SampleGrid = {
    values: raw.values.map(fn(v) { v * multiplier + offset }),
    exponent: e,
    divisor: divisor * raw.divisor,
  }
  // Validate only the final rounded samples, not a provisional map of
  // self.values: rounding before a gain and offset can cross the limit.
  let y = grid.values.map(v => grid_value(v, grid.divisor, e))
  if self.lines.is_empty() {
    return { ..self.with_values(y), precise: Some(grid), }
  }
  let source = self.lines
  let lines : Array[GridPolynomial?] = Array::make(source.length(), None)
  for i in 0..<source.length() {
    guard source[i] is Some(p) else { continue }
    let product = p.y_exp + fe
    let e = if shift.is_zero() || product < se { product } else { se }
    let offset = if shift.is_zero() {
      0N
    } else {
      (shift * p.denominator) << (se - e)
    }
    let line = p.mapped(
      factor << (product - e),
      offset,
      divisor * p.denominator,
      e,
    )
    lines[i] = Some(line)
    y[i] = line.at(self.axis[i])
    y[i + 1] = line.at(self.axis[i + 1])
  }
  { ..self.with_values(y), lines, }
}

///|
/// Apply a finite affine intensity calibration; scale may be negative.
pub fn affine_intensity(
  input : Spectrum,
  scale : Double,
  offset : Double,
) -> Spectrum raise SpectralError {
  finite(scale, "intensity scale")
  finite(offset, "intensity offset")
  if scale == 1.0 && offset == 0.0 {
    return input
  }
  if input.calibration is Some(c) {
    return c.apply(affine_values(input, scale, offset), scale, offset)
  }
  if scale == 0.0 {
    return affine_values(input, scale, offset)
  }
  if input.transmission is Some(anchor) {
    return anchor.calibrate(input, scale, offset)
  }
  guard input.optical is Some(origin) else {
    return affine_values(input, scale, offset)
  }
  // A uniform gain on transmission is a common offset in absorbance.
  // An additive correction invalidates the direct inverse, but a later
  // correction can exactly undo it, even after a reversal of polarity.
  if origin.from_absorbance && (scale < 0.0 || offset != 0.0) {
    return transmission_reference(input).calibrate(input, scale, offset)
  }
  if origin.from_absorbance && scale > 0.0 {
    let (delta, unit, multiplier, divisor) = gain_shift(scale)
    // Use the same decimal ratio on both optical grids. Multiplying by
    // binary 0.1 leaves a hidden positive signal after subtracting 1 from
    // 10 * 0.1. A neighbouring gain is NOT a verified decimal ratio.
    let calibrated = if multiplier == divisor {
      affine_values(input, scale, offset)
    } else {
      let oe = grid_exponent([offset])
      input.map_sections(
        multiplier,
        0,
        grid_integer(offset, oe) * divisor,
        oe,
        divisor,
      )
    }
    if (origin.percent && scale == 0.01) || (!origin.percent && scale == 100.0) {
      return calibrated.optical_result(
        origin.input,
        from_absorbance=true,
        percent=!origin.percent,
        measured=origin.measured,
      )
    }
    let shifted = if unit == 1N {
      affine_intensity(origin.input, 1.0, grid_value(delta, unit, 0))
    } else {
      let a = origin.input.shift_absorbance(delta, unit)
      // A uniform transmission gain commutes with a pure absorbance
      // offset. Move the gain to the reference, not the rounded inverse.
      if origin.input.calibration is Some(c) && c.slope == c.divisor {
        let reference = try affine_values(c.reference, scale, 0.0) catch {
          Invalid(_) | Numerical(_) => None
          err => raise err
        } noraise {
          t => Some(t)
        }
        if reference is Some(t) &&
          t.values.all(v => v >= 2.2250738585072014e-308) {
          { ..a, calibration: Some({ ..c, reference: t, measured: false, }), }
        } else {
          a
        }
      } else {
        a
      }
    }
    let converted = calibrated.optical_result(
      shifted,
      from_absorbance=true,
      percent=origin.percent,
      measured=origin.measured,
    )
    if origin.measured || converted.values.any(v => v < 2.2250738585072014e-308) {
      return converted
    }
    // Keep the common source of differently amplified replicates.
    let e = grid_exponent([scale, 1.0])
    let anchor = if multiplier == divisor {
      transmission_reference(input).scaled(grid_integer(scale, e), 1N << -e)
    } else {
      transmission_reference(input).scaled(multiplier, divisor)
    }
    return { ..converted, transmission: Some(anchor), }
  }
  let result = affine_values(input, scale, offset)
  if !origin.from_absorbance &&
    !origin.incomplete() &&
    input.values.all(fn(a) { a >= 0.0 }) {
    let initial : OpticalCalibration = {
      reference: origin.input.calibration_reference(),
      measured: origin.measured,
      percent: origin.percent,
      slope: 1N,
      shift: 0N,
      divisor: 1N,
    }
    return initial.apply(result, scale, offset)
  }
  result
}

///|
// Keep the pending dark correction across an absorbance calibration,
// but never chain references to older calibrations.
fn Spectrum::calibration_reference(self : Spectrum) -> Spectrum {
  guard self.transmission is Some(anchor) &&
    anchor.source.optical is Some(origin) else {
    return self
  }
  let source = {
    ..anchor.source,
    optical: Some({ ..origin, input: { ..origin.input, calibration: None, }, }),
  }
  { ..self, transmission: Some({ ..anchor, source, }), }
}

///|
fn transmission_reference(input : Spectrum) -> TransmissionReference {
  match input.transmission {
    Some(anchor) => anchor
    None => { source: input, factor: 1N, divisor: 1N, uniform: true, }
  }
}

///|
fn TransmissionReference::calibrate(
  self : TransmissionReference,
  input : Spectrum,
  scale : Double,
  offset : Double,
) -> Spectrum raise SpectralError {
  let (_, _, m, d) = gain_shift(scale.abs())
  let e = grid_exponent([scale, 1.0])
  let (num, den) = if m == d {
    (grid_integer(scale, e), 1N << -e)
  } else {
    (if scale < 0.0 { -m } else { m }, d)
  }
  let result = if m == d {
    affine_values(input, scale, offset)
  } else {
    let oe = grid_exponent([offset])
    input.map_sections(num, 0, grid_integer(offset, oe) * den, oe, den)
  }
  result.reconcile_transmission(self.scaled(num, den))
}

///|
fn TransmissionReference::scaled(
  self : TransmissionReference,
  num : BigInt,
  den : BigInt,
) -> TransmissionReference {
  let top = self.factor * num
  let bottom = self.divisor * den
  let g = grid_gcd(top.abs(), bottom)
  { ..self, factor: top / g, divisor: bottom / g, }
}

///|
// Test exact cross-products on the common grid. No epsilon can distinguish
// a cancelled offset from a real deficit smaller than one displayed ulp.
fn Spectrum::reconcile_transmission(
  self : Spectrum,
  anchor : TransmissionReference,
) -> Spectrum raise SpectralError {
  guard anchor.source.optical is Some(origin) &&
    origin.from_absorbance &&
    !anchor.factor.is_zero() &&
    anchor.factor.abs().bit_length() <= 4096 &&
    anchor.divisor.bit_length() <= 4096 else {
    return self
  }
  let pending = { ..self, transmission: Some(anchor), }
  if anchor.factor < 0N {
    return pending
  }
  let a = anchor.source.sample_grid()
  let b = self.sample_grid()
  let e = if a.exponent < b.exponent { a.exponent } else { b.exponent }
  let left = (b.divisor * anchor.factor) << (a.exponent - e)
  let right = (a.divisor * anchor.divisor) << (b.exponent - e)
  let indices = Array::makei(self.length(), fn(i) {
    if a.values[i] * left == b.values[i] * right {
      i
    } else {
      -1
    }
  })
  let all = !indices.contains(-1)
  if !all && anchor.uniform {
    return pending
  }
  let inverse = if anchor.factor == anchor.divisor {
    origin.input
  } else {
    let ln2 = transmission_ln(2N, 1N)
    let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
    let delta = [0N]
    optical_logs([anchor.factor], anchor.divisor, ln2, 0, 1, delta)
    origin.input.shift_absorbance(delta[0], ln10)
  }
  if all {
    let result = self.optical_result(
      inverse,
      from_absorbance=true,
      percent=origin.percent,
      measured=origin.measured,
    )
    if anchor.factor == anchor.divisor ||
      self.values.any(v => v < 2.2250738585072014e-308) {
      return result
    }
    return { ..result, transmission: Some({ ..anchor, uniform: true, }), }
  }
  let measured = measured_absorbance(
    self,
    if origin.percent {
      100.0
    } else {
      1.0
    },
    partial=true,
    measured=origin.measured,
  )
  let recovered = measured.recover_channels(inverse, indices)
  let calibrated = self.optical_result(
    recovered,
    from_absorbance=true,
    percent=origin.percent,
  )
  { ..calibrated, transmission: Some(anchor), }
}

///|
// Compose on the absorbance grid *before* exponentiating. Multiplying
// separately rounded 10^(-b) factors can leave a normalizable residual
// even for b followed by -b. Keep a bounded, exact dyadic pair instead.
fn OpticalCalibration::apply(
  self : OpticalCalibration,
  result : Spectrum,
  scale : Double,
  offset : Double,
) -> Spectrum raise SpectralError {
  if scale == 0.0 {
    return result
  }
  let e = grid_exponent([scale, offset, 1.0])
  let k = grid_integer(scale, e)
  let slope = self.slope * k
  let shift = self.shift * k + self.divisor * grid_integer(offset, e)
  let divisor = self.divisor << -e
  let common = grid_gcd(grid_gcd(slope.abs(), shift.abs()), divisor)
  let c = {
    ..self,
    slope: slope / common,
    shift: shift / common,
    divisor: divisor / common,
  }
  if c.divisor.bit_length() > 4096 ||
    c.slope.abs().bit_length() > 4096 ||
    c.shift.abs().bit_length() > 4096 {
    return result
  }
  let pending = { ..result, calibration: Some(c), }
  // Only an actual conversion needs a physical, representable inverse.
  // A later calibration may undo a negative or very large intermediate.
  if result.values.any(fn(a) { a < 0.0 }) || c.shift.abs() > 307N * c.divisor {
    return pending
  }
  let full = if c.percent { 100.0 } else { 1.0 }
  let identity = c.slope == c.divisor && c.shift == 0N
  let scaled = if identity {
    c.reference
  } else {
    guard c.transmission_power(full) is Some(t) else { return pending }
    t
  }
  if scaled.values.any(fn(t) { t < 2.2250738585072014e-308 || t > full }) {
    return pending
  }
  {
    ..pending,
    optical: Some({
      input: scaled,
      percent: c.percent,
      from_absorbance: false,
      measured: identity && c.measured,
    }),
  }
}

///|
// Decimal gains are the rounded representations of exact unit changes.
// A log quotient can miss the integer by one ulp. Verify the proposed
// power of ten against its correctly rounded value, not a tolerance.
fn gain_shift(
  scale : Double,
) -> (BigInt, BigInt, BigInt, BigInt) raise SpectralError {
  let delta = -@math.ln(scale) / @math.ln(10.0)
  let k = (delta.abs() + 0.5).to_int()
  let ten = 10N.pow(BigInt::from_int(k))
  if scale < 1.0 {
    if scale == grid_value(1N, ten, 0) {
      return (BigInt::from_int(k), 1N, 1N, ten)
    }
  } else if scale == grid_value(ten, 1N, 0) {
    return (-BigInt::from_int(k), 1N, ten, 1N)
  }
  // A measured absorbance and its calibration must use the SAME log
  // grid. A Double approximation to log10(2) would survive subtraction
  // from -log10(1/2), producing a nonzero, normalizable blank.
  let e = grid_exponent([scale, 1.0])
  let n = grid_integer(scale, e)
  let d = grid_integer(1.0, e)
  let ln2 = transmission_ln(2N, 1N)
  let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
  let logs = [0N]
  if n > d {
    optical_logs([d], n, ln2, 0, 1, logs)
    (-logs[0], ln10, 1N, 1N)
  } else {
    optical_logs([n], d, ln2, 0, 1, logs)
    (logs[0], ln10, 1N, 1N)
  }
}

///|
// Add a common rational offset, keeping the original channel differences.
// Retain a shared divisor even when a pipeline applies several gains.
fn Spectrum::shift_absorbance(
  self : Spectrum,
  delta : BigInt,
  unit : BigInt,
) -> Spectrum raise SpectralError {
  if !self.lines.is_empty() {
    return self.map_sections(unit, 0, delta, 0, unit)
  }
  let raw = self.sample_grid()
  let (factor, shift, divisor, e) = raw.offset_map(delta, unit)
  if self.projection is Some(p) {
    return p.mapped(factor, shift, divisor, e).sample(self.axis)
  }
  let values = raw.values.map(v => v * factor + shift)
  let grid : SampleGrid = { values, exponent: e, divisor, }
  let y = values.map(v => grid_value(v, divisor, e))
  { ..self.with_values(y), precise: Some(grid), }
}

///|
fn SampleGrid::offset_map(
  self : SampleGrid,
  delta : BigInt,
  unit : BigInt,
) -> (BigInt, BigInt, BigInt, Int32) {
  let e = if self.exponent < 0 { self.exponent } else { 0 }
  let g = grid_gcd(self.divisor, unit)
  let divisor = self.divisor * (unit / g)
  let factor = (unit / g) << (self.exponent - e)
  let shift = (delta * (self.divisor / g)) << -e
  (factor, shift, divisor, e)
}

///|
// Floor of the square root of a strictly positive integer.
fn integer_root(value : BigInt) -> BigInt {
  let mut r = 1N << ((value.bit_length() + 1) / 2)
  while true {
    let next = (r + value / r) >> 1
    if next >= r {
      break
    }
    r = next
  }
  r
}

///|
// Remove exact powers whose order divides an exponent denominator.
fn root_component(f : BigInt, divisor : BigInt) -> (BigInt, BigInt) {
  let mut base = f
  let mut multiplicity = 1N
  let mut order = 2
  while order < base.bit_length() &&
        multiplicity * BigInt::from_int(order) <= divisor {
    let k = BigInt::from_int(order)
    if (divisor % (multiplicity * k)).is_zero() &&
      reference_root(base, k) is Some(root) {
      base = root
      multiplicity = multiplicity * k
    } else {
      order += 1
    }
  }
  (base, multiplicity)
}

///|
// Extract whole powers before rounding an irrational root. In particular
// sqrt(3*k*k) must use the SAME multiplier for every k. Equal radicals
// in numerator and denominator then cancel, without a tolerance test.
fn relative_root(
  value : BigInt,
  degree : Int32,
  factors : Array[BigInt],
) -> BigInt {
  let (odd, bits) = optical_parts(value)
  let mut whole = 1N << (bits / degree)
  let mut radicand = 1N << (bits % degree)
  let mut rest = odd
  for f in factors {
    if rest == 1N {
      break
    }
    let mut count = 0
    while (rest % f).is_zero() {
      rest = rest / f
      count += 1
    }
    if count >= degree {
      whole = whole * f.pow(BigInt::from_int(count / degree))
    }
    if count % degree != 0 {
      radicand = radicand * f.pow(BigInt::from_int(count % degree))
    }
  }
  radicand = radicand * rest
  if radicand == 1N {
    return whole << 192
  }
  if degree > 16 || (degree & (degree - 1)) != 0 {
    // Non-dyadic roots are needed for absorbance ranges of e.g. three
    // decades. Round the remaining radical only, not its rational scale.
    let ln2 = transmission_ln(2N, 1N)
    let log = optical_log(radicand, ln2)
    let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
    let d = BigInt::from_int(degree) * ln10
    let k = (log + d - 1N) / d
    return whole * 10N.pow(k) * transmission_mantissa(k * d - log, d, ln10)
  }
  // floor(sqrt(floor(x))) = floor(sqrt(x)) for x >= 0.
  let mut root = radicand << (192 * degree)
  let mut q = degree
  while q > 1 {
    root = integer_root(root)
    q = q / 2
  }
  whole * root
}

///|
fn OpticalCalibration::transmission_power(
  self : OpticalCalibration,
  unit : Double,
) -> Spectrum? raise SpectralError {
  // Bound the size of the actual powers, not the path length in mm.
  // A negative slope reverses the ratio *after* radical cancellation.
  // Never materialize an unphysical intermediate reciprocal as a Double.
  let h = grid_gcd(self.slope.abs(), self.divisor)
  let reciprocal = self.slope < 0N
  let power = self.slope.abs() / h
  let root = self.divisor / h
  if power < 1N || power > 4096N || root > 1024N {
    return None
  }
  let source = self.reference
  let (t, full) = optical_grid(source, unit, measured=self.measured) catch {
    Invalid(_) => return None
    error => raise error
  }
  let mut common = full
  for v in t {
    common = optical_gcd(common, v)
    if common == 1N {
      break
    }
  }
  let mut d = full / common
  for i in 0..<t.length() {
    t[i] = t[i] / common
  }
  let q = root.to_int()
  if (d.bit_length() - 1) * power.to_int() >= 4096 * q ||
    d.bit_length() * power.to_int() > 32768 {
    return None
  }
  let mut factor = if unit == 100.0 { 100N } else { 1N }
  let mut denominator = 1N
  // A decimal offset may cancel a radical in the measured fraction:
  // sqrt(0.1)*10^(-0.5) is exactly 0.1, not two rounded factors.
  let decimal = (if reciprocal { -self.shift } else { self.shift }) * root
  let mut multiplier = 1N
  let mut divisor = 1N
  if decimal % self.divisor == 0N && decimal.abs() <= 1024N * self.divisor {
    let ten = 10N.pow(decimal.abs() / self.divisor)
    if decimal < 0N {
      multiplier = ten
    } else {
      divisor = ten
    }
  } else {
    let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
    let (n, den) = inverse_fraction(self.shift, self.divisor, ln10)
    factor = factor * n
    denominator = den
  }
  if q > 1 {
    // Read original channels across chunk boundaries; never factor a
    // neighbour whose root has already been taken.
    let raw = t.copy()
    let full_power = d.pow(power) * divisor
    optical_ranges(raw, d, 0, t.length(), fn(lo, hi, factors) {
      if factors.is_empty() {
        factors.push(5N)
      }
      // A coprime component may itself be a perfect power.
      for j in 0..<factors.length() {
        while true {
          let root = integer_root(factors[j])
          if root * root != factors[j] {
            break
          }
          factors[j] = root
        }
      }
      if lo == 0 {
        d = relative_root(full_power, q, factors)
      }
      for i in lo..<hi {
        t[i] = relative_root(raw[i].pow(power) * multiplier, q, factors)
      }
    })
    if d.bit_length() > 4096 {
      return None
    }
  } else {
    d = d.pow(power) * divisor
    if d.bit_length() > 4096 {
      return None
    }
    for i in 0..<t.length() {
      t[i] = t[i].pow(power) * multiplier
    }
  }
  if reciprocal {
    // The reciprocal has a different denominator in each channel.
    // Reduce before choosing a common grid, including the unit exactly once.
    let v = d * factor
    let den = Array::make(t.length(), 1N)
    let y = Array::make(t.length(), 0.0)
    for i in 0..<t.length() {
      let bottom = t[i] * denominator
      let g = grid_gcd(v, bottom)
      t[i] = v / g
      den[i] = bottom / g
      y[i] = grid_value(t[i], den[i], 0)
    }
    return Some(source.with_values(y).use_fractions(t, den, 0, 1N))
  }
  d = d * denominator
  if d.bit_length() > 4096 {
    return None
  }
  let e = 0
  let y = Array::make(t.length(), 0.0)
  for i in 0..<t.length() {
    t[i] = t[i] * factor
    y[i] = grid_value(t[i], d, e)
  }
  let grid = { values: t, divisor: d, exponent: e, }
  let result = { ..source.with_values(y), precise: Some(grid), }
  // Adding a common absorbance offset multiplies the whole corrected
  // transmission, including its dark term. Powers are not affine.
  if self.slope == self.divisor && source.transmission is Some(anchor) {
    let gain = anchor.scaled(
      multiplier * factor,
      divisor * denominator * (if unit == 100.0 { 100N } else { 1N }),
    )
    if gain.factor.abs().bit_length() <= 4096 &&
      gain.divisor.bit_length() <= 4096 {
      return Some({ ..result, transmission: Some(gain), })
    }
  }
  Some(result)
}

///|
fn affine_values(
  input : Spectrum,
  scale : Double,
  offset : Double,
) -> Spectrum raise SpectralError {
  if scale == 1.0 && offset == 0.0 {
    return input
  }
  if scale == 0.0 {
    return input.with_values(Array::make(input.length(), offset))
  }
  if input.shape() is Some(p) {
    let se = grid_exponent([scale])
    let product = p.y_exp + se
    let oe = grid_exponent([offset])
    let e = if offset == 0.0 || product < oe { product } else { oe }
    let factor = grid_integer(scale, se) << (product - e)
    let shift = grid_integer(offset, e) * p.denominator
    return p.mapped(factor, shift, p.denominator, e).sample(input.axis)
  }
  let se = grid_exponent([scale])
  let oe = grid_exponent([offset])
  input.map_sections(
    grid_integer(scale, se),
    se,
    grid_integer(offset, oe),
    oe,
    1N,
  )
}

///|
// Compute one affine map on the unrounded numerator grid. In particular,
// n*y - sum is exactly zero at a mean channel. Recentring after division
// by a rounded scale could give that channel a spurious sign.
fn Spectrum::normalize_grid(
  self : Spectrum,
  center~ : Bool = false,
  range~ : Bool = false,
) -> Spectrum raise SpectralError {
  let source = { ..self, projection: self.shape(), }
  let grid = source.sample_grid()
  let raw = grid.values
  let mut low = raw[0]
  let mut high = low
  let mut total = 0N
  let mut squares = 0N
  for v in raw {
    if v < low {
      low = v
    }
    if v > high {
      high = v
    }
    if !range {
      squares = squares + v * v
      if center {
        total = total + v
      }
    }
  }
  let n = if center { BigInt::from_int(self.length()) } else { 1N }
  let offset = if range { low } else { total }
  let (divisor, exponent, weight) = if range {
    // A precise crop or affine map can hide real variation in the rounded values.
    if low == high {
      raise Numerical("constant spectrum has no range")
    }
    (high - low, 0, 1N)
  } else {
    if center && low == high {
      raise Numerical("SNV requires nonconstant intensities")
    }
    let left = (low * n - offset).abs()
    let right = (high * n - offset).abs()
    let peak = if left > right { left } else { right }
    if peak.is_zero() {
      raise Numerical("cannot normalize a zero spectrum")
    }
    // For SNV the squared norm of n*y - sum is n*variance/(n-1).
    // Rationalize that denominator before the square root. Dividing by a
    // peak first can make even the exact norm 4 into 3 * rounded(4/3).
    let (radicand, weight) = if center {
      let variance = n * squares - total * total
      if variance * 10000000000000000000000000000N <= (n - 1N) * squares {
        raise Numerical(
          "SNV rejects near-constant intensities (sample deviation <= 1e-14 times RMS)",
        )
      }
      (n * variance * (n - 1N), n - 1N)
    } else {
      (squares, 1N)
    }
    // Reduce to the primitive direction *before* approximating a root.
    // Opposite responses then share the very same irrational factor,
    // even when the raw spectra have different gains and DC offsets.
    let mut common = peak
    for v in raw {
      common = grid_gcd(common, (n * v - offset).abs())
      if common == 1N {
        break
      }
    }
    let norm = radicand / (common * common)
    let root = integer_root(norm)
    if root * root == norm {
      (root * common, 0, weight)
    } else {
      (integer_root(norm << 384) * common, 192, weight)
    }
  }
  let slope = n * weight
  let shift = -offset * weight
  let result = if source.projection is Some(p) {
    p.mapped(slope, shift, divisor, exponent).sample(self.axis)
  } else if !range && !self.lines.is_empty() {
    self.map_sections(
      slope * grid.divisor,
      exponent - grid.exponent,
      shift,
      exponent,
      divisor,
    )
  } else {
    let values = raw.map(fn(v) { slope * v + shift })
    let y = values.map(v => grid_value(v, divisor, exponent))
    { ..self.with_values(y), precise: Some({ values, exponent, divisor, }), }
  }
  // Normalization is itself affine on this grid. A later calibration
  // may cancel the offset exactly, even though the normalized minimum
  // has no logarithm. Never infer that cancellation from displayed T.
  let anchor = transmission_reference(self)
  guard anchor.source.optical is Some(origin) && origin.from_absorbance else {
    return result
  }
  let k = exponent - grid.exponent
  let num = slope * grid.divisor
  let gain = if k >= 0 {
    anchor.scaled(num << k, divisor)
  } else {
    anchor.scaled(num, divisor << -k)
  }
  result.reconcile_transmission(gain)
}

///|
/// Standard normal variate using sample standard deviation (n-1).
pub fn snv(input : Spectrum) -> Spectrum raise SpectralError {
  input.normalize_grid(center=true)
}

///|
/// Normalize the full vector to unit Euclidean norm, retaining sign.
pub fn unit_vector(input : Spectrum) -> Spectrum raise SpectralError {
  input.normalize_grid().after_transmission_gain(input)
}

///|
// Positive rescaling changes every absorbance by the same constant.
// Anchor that constant at the strongest resulting transmission rather
// than dividing two scales or subtracting two large rounded logarithms.
// An additive scatter correction does not preserve transmission ratios.
fn Spectrum::after_transmission_gain(
  self : Spectrum,
  source : Spectrum,
) -> Spectrum raise SpectralError {
  if self.transmission is Some(_) || self.optical is Some(_) {
    return self
  }
  guard source.optical is Some(origin) && origin.from_absorbance else {
    return self
  }
  let a = origin.input.sample_grid()
  // Nonpositive corrected transmissions have no logarithm. Do not use
  // their masked inverse as an anchor even when only a later crop will
  // remove them. Among tied displayed peaks use the precise absorbance.
  let mut best = 0
  for i in 1..<self.length() {
    if self.values[i] > self.values[best] ||
      (self.values[i] == self.values[best] && a.values[i] < a.values[best]) {
      best = i
    }
  }
  let peak = self.values[best]
  let low = a.values[best]
  if peak < 2.2250738585072014e-308 {
    return self
  }
  let percent = peak > 1.0
  let (delta, unit, _, _) = gain_shift(peak)
  let anchor = delta + (if percent { 2N * unit } else { 0N })
  let (factor, offset, divisor, e) = a.offset_map(anchor, unit)
  let values = a.values.map(fn(v) { (v - low) * factor + offset })
  let y = values.map(v => grid_value(v, divisor, e))
  let grid : SampleGrid = { values, exponent: e, divisor, }
  let shifted = { ..self.with_values(y), precise: Some(grid), }
  self.optical_result(shifted, from_absorbance=true, percent~)
}

///|
/// Map min/max onto [0,1]. A constant spectrum is rejected explicitly.
pub fn range_normalize(input : Spectrum) -> Spectrum raise SpectralError {
  let result = input.normalize_grid(range=true)
  guard input.optical is Some(origin) && !origin.from_absorbance else {
    return result
  }
  // Over k complete decades the inverse is (T / max(T))^(1/k).
  // Certify that span on actual transmission samples, not by rounding
  // a difference of logarithms. This includes the identity at [0,1].
  let unit = if origin.percent { 100.0 } else { 1.0 }
  let (t, _) = optical_grid(origin.input, unit) catch { _ => return result }
  let mut low = t[0]
  let mut high = t[0]
  let mut common = t[0]
  for v in t {
    if v < low {
      low = v
    }
    if v > high {
      high = v
    }
    common = optical_gcd(common, v)
  }
  let mut degree = 0
  while low < high && degree < 326 {
    low = low * 10N
    degree += 1
  }
  if low != high || degree == 0 {
    return result
  }
  high = high / common
  if high.bit_length() > 4096 {
    return result
  }
  for i in 0..<t.length() {
    t[i] = t[i] / common
  }
  result.root_inverse(t, high, degree, origin.percent)
}

///|
// Both an absorbance mean and a span of k decades require the same
// operation: take a common k-th root without rounding shared factors.
fn Spectrum::root_inverse(
  self : Spectrum,
  t : Array[BigInt],
  high : BigInt,
  degree : Int32,
  percent : Bool,
  offset? : (BigInt, BigInt),
) -> Spectrum raise SpectralError {
  let d = Array::make(t.length(), high)
  if degree > 1 {
    // Never send a missing channel to the positive factorization code.
    let raw = t.map(fn(v) { if v.is_zero() { 1N } else { v } })
    optical_ranges(raw, high, 0, t.length(), fn(lo, hi, factors) {
      for j in 0..<factors.length() {
        factors[j] = root_component(factors[j], BigInt::from_int(degree)).0
      }
      let scale = relative_root(high, degree, factors)
      for i in lo..<hi {
        if t[i].is_zero() {
          d[i] = 0N
          continue
        }
        t[i] = relative_root(raw[i], degree, factors)
        d[i] = scale
      }
    })
  }
  if offset is Some((num, den)) {
    // A fractional OD shift is one shared multiplier. Apply it once to
    // the reduced root grid; independent exponentials can bend a line.
    let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
    let (factor, scale) = inverse_fraction(num, den, ln10)
    if factor.is_zero() {
      return self
    }
    for i in 0..<t.length() {
      t[i] = t[i] * factor
      d[i] = d[i] * scale
    }
  }
  self.cache_inverse(t, d, self.sample_grid(), percent)
}

///|
// ln(a/b) for 1 <= a/b <= 2 via 2*atanh((a-b)/(a+b)). The argument
// is at most 1/3; each term loses at least three bits. Keep 32 guard
// bits beyond 160, including for a one-ulp deficit at 100%.
fn transmission_ln(a : BigInt, b : BigInt) -> BigInt {
  let mut term = ((a - b) << 192) / (a + b)
  let square = (term * term) >> 192
  let mut sum = term
  let mut k = 3N
  while !term.is_zero() {
    term = (term * square) >> 192
    sum = sum + term / k
    k = k + 2N
  }
  sum << 1
}

///|
// Separate the exact binary scale before taking a logarithm. In particular,
// multiplying a sample by any power of two changes only this integer part.
fn optical_parts(v : BigInt) -> (BigInt, Int32) {
  let mut odd = v
  let mut shift = 0
  let block = 1N << 64
  while (odd % block).is_zero() {
    odd = odd >> 64
    shift += 64
  }
  let tail = (odd % block).to_uint64().ctz()
  (odd >> tail, shift + tail)
}

///|
// Most odd factors are at most the 53 bits of a measured mantissa. Avoid
// allocating BigInts for every Euclidean step on unrelated channels.
fn optical_gcd(x : BigInt, y : BigInt) -> BigInt {
  if x.bit_length() > 64 || y.bit_length() > 64 {
    return grid_gcd(x, y)
  }
  let mut a = x.to_uint64()
  let mut b = y.to_uint64()
  while b != 0UL {
    let r = a % b
    a = b
    b = r
  }
  BigInt::from_uint64(a)
}

///|
// Split shared integer factors by gcd, not by estimating the shape of a
// spectrum. Pairwise coprime components give *one* log per component, so
// products and powers stay additive even across reversals and masked peaks.
// Bound the table for arbitrary, unrelated observations. Exceeding the
// bound triggers subdivision, not a spectrum-wide loss of shared factors.
fn optical_basis(t : Array[BigInt], full : BigInt) -> Array[BigInt] {
  let factors = [5N]
  let pending = []
  for k in 0..<=t.length() {
    let (odd, _) = optical_parts(if k == t.length() { full } else { t[k] })
    pending.push(odd)
    while pending.pop() is Some(v) {
      if v == 1N {
        continue
      }
      let mut new_factor = true
      for i in 0..<factors.length() {
        let f = factors[i]
        let g = optical_gcd(f, v)
        if g == 1N {
          continue
        }
        if g != f {
          factors[i] = g
          pending.push(f / g)
        }
        let mut rest = v / g
        while (rest % g).is_zero() {
          rest = rest / g
        }
        if rest != 1N {
          pending.push(rest)
        }
        new_factor = false
        break
      }
      if new_factor {
        if factors.length() >= 32 {
          return []
        }
        factors.push(v)
      }
    }
  }
  factors
}

///|
// Return a fixed-point natural log. The base-10 divisor is shared by all
// channels, rather than rounding each division before later subtraction.
fn optical_log(v : BigInt, ln2 : BigInt) -> BigInt {
  let power = v.bit_length() - 1
  BigInt::from_int(power) * ln2 + transmission_ln(v, 1N << power)
}

///|
// Only direct observations certify equal products. A transmission
// reconstructed from a rounded logarithm is not such an observation.
fn Spectrum::measured_calibration(self : Spectrum) -> OpticalCalibration? {
  if self.calibration is Some(c) {
    return if c.measured { Some(c) } else { None }
  }
  guard self.optical is Some(src) && !src.from_absorbance && src.measured else {
    return None
  }
  Some({
    reference: src.input,
    percent: src.percent,
    measured: true,
    slope: 1N,
    shift: 0N,
    divisor: 1N,
  })
}

///|
fn optical_grid(
  input : Spectrum,
  denominator : Double,
  residuals~ : Bool = false,
  measured~ : Bool = true,
) -> (Array[BigInt], BigInt) raise SpectralError {
  let source = input.sample_grid()
  let e = if source.exponent < 0 { source.exponent } else { 0 }
  let t = source.values.map(fn(v) { v << (source.exponent - e) })
  // A calibrated full-scale reading (e.g. 100 * 0.01) can differ from
  // one by a fraction of an ulp. Use its grid unit as the reference. Do
  // not round unrelated measurements and destroy their exact ratios.
  let mut full = grid_integer(denominator, e) * source.divisor
  let mut observed = false
  for i in 0..<input.length() {
    if measured && input.values[i] == denominator && (!observed || t[i] > full) {
      full = t[i]
      observed = true
    }
  }
  for i in 0..<input.length() {
    if measured && input.values[i] == denominator {
      t[i] = full
    }
    // Internal inverses of signed absorbance residuals can exceed full
    // scale or be unavailable (zero). Public conversions remain strict.
    if !residuals && (t[i] <= 0N || t[i] > full) {
      raise Invalid("transmittance outside physical interval")
    }
  }
  (t, full)
}

///|
fn optical_ranges(
  t : Array[BigInt],
  full : BigInt,
  lo : Int32,
  hi : Int32,
  visit : (Int32, Int32, Array[BigInt]) -> Unit,
) -> Unit {
  let count = hi - lo
  // Rebuild small tables locally when a large collection of unrelated
  // channels cannot share one. Both sides of a split include neighbouring
  // samples, so a peak spanning the split has the same multiplicative
  // context. Only write each owned channel once.
  let start = if lo < 8 { 0 } else { lo - 8 }
  let stop = if hi + 8 > t.length() { t.length() } else { hi + 8 }
  let nearby = if start == 0 && stop == t.length() {
    t
  } else {
    Array::makei(stop - start, fn(i) { t[start + i] })
  }
  let factors = optical_basis(nearby, full)
  if factors.is_empty() && count > 1 {
    let mid = lo + count / 2
    optical_ranges(t, full, lo, mid, visit)
    optical_ranges(t, full, mid, hi, visit)
    return
  }
  visit(lo, hi, factors)
}

///|
fn optical_logs(
  t : Array[BigInt],
  full : BigInt,
  ln2 : BigInt,
  lo : Int32,
  hi : Int32,
  out : Array[BigInt],
) -> Unit {
  // A repeated reading is the same observation even across two local
  // factor bases. Reuse its logarithm, not just its displayed Double.
  let observed : Map[BigInt, BigInt] = Map([])
  optical_ranges(t, full, lo, hi, fn(start, stop, factors) {
    let logs = factors.map(fn(f) { optical_log(f, ln2) })
    let log_value = fn(v : BigInt) {
      if factors.is_empty() {
        return optical_log(v, ln2)
      }
      let (odd, shift) = optical_parts(v)
      let mut u = odd
      let mut result = BigInt::from_int(shift) * ln2
      for i in 0..<factors.length() {
        if u == 1N {
          break
        }
        let f = factors[i]
        while (u % f).is_zero() {
          u = u / f
          result = result + logs[i]
        }
      }
      result
    }
    let reference = log_value(full)
    for i in start..<stop {
      let v = t[i]
      if observed.get(v) is Some(previous) {
        out[i] = previous
        continue
      }
      let delta = reference - log_value(v)
      out[i] = if delta.abs() < 1048576N && v != full {
        if v < full {
          transmission_ln(full, v)
        } else {
          -transmission_ln(v, full)
        }
      } else {
        delta
      }
      observed[v] = out[i]
    }
  })
}

///|
// For coprime positive p,q, a^q == b^p iff both are powers of the
// same integer. Cancel the smaller power using exact division, without
// ever raising numbers to exponents derived from coordinate spacings.
fn matching_powers(a : BigInt, b : BigInt, p : BigInt, q : BigInt) -> Bool {
  if a == 1N || b == 1N {
    return a == b
  }
  if p >= BigInt::from_int(a.bit_length()) ||
    q >= BigInt::from_int(b.bit_length()) {
    return false
  }
  let mut x = a
  let mut y = b
  let mut m = p
  let mut n = q
  while m != n {
    if m > n {
      if x <= y || !(x % y).is_zero() {
        return false
      }
      x = x / y
      m = m - n
    } else {
      if y <= x || !(y % x).is_zero() {
        return false
      }
      y = y / x
      n = n - m
    }
  }
  x == y
}

///|
// Test (a/b)^q == (b/c)^p separately on the reduced numerators and
// denominators. Equal ratios also certify a line in sample index even
// if the physical axis is irregular (used by channel-based baselines).
fn optical_steps(
  a : BigInt,
  b : BigInt,
  c : BigInt,
  left : BigInt,
  right : BigInt,
) -> (BigInt, BigInt)? {
  if b * b == a * c {
    return Some((1N, 1N))
  }
  if left == right || !((a > b && b > c) || (a < b && b < c)) {
    return None
  }
  let unit = grid_gcd(left, right)
  let p = left / unit
  let q = right / unit
  let ab = grid_gcd(a, b)
  let bc = grid_gcd(b, c)
  if matching_powers(a / ab, b / bc, p, q) &&
    matching_powers(b / ab, c / bc, p, q) {
    Some((p, q))
  } else {
    None
  }
}

///|
fn Spectrum::optical_result(
  self : Spectrum,
  input : Spectrum,
  from_absorbance~ : Bool,
  percent~ : Bool,
  measured~ : Bool = false,
) -> Spectrum raise SpectralError {
  // Only absorbance carries an absorbance calibration. In particular a
  // fresh measurement in a different role must not inherit the prior one.
  let source = {
    ..input,
    transmission: if from_absorbance {
      None
    } else {
      input.transmission
    },
    optical: None,
    calibration: if from_absorbance {
      input.calibration
    } else {
      None
    },
  }
  // A later gain can bring a subnormal transmission back into the normal
  // range, but cannot undo the quantization. Commit the actual reading
  // on both grids now, preserving all unaffected channels independently.
  if from_absorbance &&
    self.values.any(fn(t) { t >= 0.0 && t < 2.2250738585072014e-308 }) {
    let indices = Array::makei(self.length(), fn(i) {
      if self.values[i] >= 0.0 && self.values[i] < 2.2250738585072014e-308 {
        -1
      } else {
        i
      }
    })
    let observed = self.with_values(self.values).recover_channels(self, indices)
    // Other channels may be outside the inverse domain until a later
    // calibration or crop. Do not take their logarithm in this step.
    let tiny = self.with_values(
      Array::makei(self.length(), fn(i) {
        if indices[i] < 0 && self.values[i] > 0.0 {
          self.values[i]
        } else {
          1.0
        }
      }),
    )
    let observed_log = measured_absorbance(
      tiny,
      if percent {
        100.0
      } else {
        1.0
      },
    )
    let inverse = observed_log.recover_channels(source, indices)
    return {
      ..observed,
      optical: Some({ input: inverse, from_absorbance, percent, measured, }),
    }
  }
  {
    ..self,
    transmission: None,
    calibration: if from_absorbance {
      None
    } else {
      self.calibration
    },
    optical: Some({ input: source, from_absorbance, percent, measured, }),
  }
}

///|
// A negative index denotes a changed measurement. Restore only channels
// whose original sample is known, never a neighbouring approximation.
fn Spectrum::recover_channels(
  self : Spectrum,
  original : Spectrum,
  indices : Array[Int32],
) -> Spectrum raise SpectralError {
  let a = original.sample_grid()
  let b = self.sample_grid()
  let e = if a.exponent < b.exponent { a.exponent } else { b.exponent }
  let y = self.values()
  let v = Array::make(self.length(), 0N)
  let d = Array::make(self.length(), 1N)
  for i in 0..<self.length() {
    let j = indices[i]
    if j < 0 {
      v[i] = b.values[i] << (b.exponent - e)
      d[i] = b.divisor
    } else {
      y[i] = original.values[j]
      v[i] = a.values[j] << (a.exponent - e)
      d[i] = a.divisor
    }
  }
  self.with_values(y).use_fractions(v, d, e, a.divisor)
}

///|
/// Convert transmittance to absorbance. Values must lie in (0,1] (fraction)
/// or (0,100] (percent). Zero is rejected instead of being silently clipped.
pub fn absorbance(
  input : Spectrum,
  percent~ : Bool = false,
) -> Spectrum raise SpectralError {
  let denominator = if percent { 100.0 } else { 1.0 }
  for t in input.values {
    if t <= 0.0 || t > denominator {
      raise Invalid("transmittance outside physical interval")
    }
  }
  // A measured T -> A -> T round trip must use the same full-scale
  // reference as direct calibration (e.g. (1/3)*3 rounded to one).
  // Do not apply this rule to T synthesized from a weak absorbance.
  if input.optical is Some(origin) &&
    origin.from_absorbance &&
    !(origin.measured && input.values.contains(denominator)) {
    // Reading fractions as percentages adds log10(100) to absorbance.
    // The public domain check above still applies in the opposite direction.
    let original = if origin.percent == percent {
      origin.input
    } else {
      affine_intensity(origin.input, 1.0, if percent { 2.0 } else { -2.0 })
    }
    // A subnormal reading has lost significant digits; a positive excess
    // rounded to full scale has a public absorbance of zero. Re-measure
    // only those channels, not unrelated weak deficits at the same scale.
    let result = if original.values.all(a => a >= 0.0) &&
      input.values.all(t => t >= 2.2250738585072014e-308) {
      original
    } else {
      let measured = measured_absorbance(input, denominator)
      let indices = Array::makei(input.length(), fn(i) {
        if input.values[i] < 2.2250738585072014e-308 || original.values[i] < 0.0 {
          -1
        } else {
          i
        }
      })
      measured.recover_channels(original, indices)
    }
    return result.optical_result(
      input,
      from_absorbance=false,
      percent~,
      measured=origin.measured,
    )
  }
  if input.transmission is Some(anchor) &&
    anchor.source.optical is Some(src) &&
    !src.measured {
    let signed = measured_absorbance(
      input,
      denominator,
      partial=true,
      measured=false,
    )
    let g = signed.sample_grid()
    let values = g.values.map(v => if v < 0N { 0N } else { v })
    let y = signed.values.map(v => if v < 0.0 { 0.0 } else { v })
    let result = { ..signed.with_values(y), precise: Some({ ..g, values, }), }
    return result.optical_result(input, from_absorbance=false, percent~)
  }
  measured_absorbance(input, denominator).optical_result(
    input,
    from_absorbance=false,
    percent~,
    measured=true,
  )
}

///|
fn measured_absorbance(
  input : Spectrum,
  denominator : Double,
  partial~ : Bool = false,
  measured~ : Bool = true,
) -> Spectrum raise SpectralError {
  let n = input.length()
  // Represent the actual ratio before taking any logarithm. This avoids
  // both percent underflow and inconsistent rounding at unit boundaries.
  let (t, full) = optical_grid(input, denominator, residuals=partial, measured~)
  // A private inverse may be needed before the caller has cropped dark
  // channels. Only log positive readings; T itself is the validity mask.
  // Overrange readings have a signed log and can later be scaled down.
  // Public absorbance() still rejects both before consulting this cache.
  if partial {
    for i in 0..<n {
      if input.values[i] <= 0.0 {
        t[i] = full
      }
    }
  }
  let valid = if partial { Some(input.values) } else { None }
  product_absorbance(input.axis, t, full, 1, valid?)
}

///|
// A mean of measured absorbances is a single log of an exact product
// divided by the count. Independent rounded logs need not add to zero.
fn product_absorbance(
  axis : Array[Double],
  t : Array[BigInt],
  full : BigInt,
  count : Int32,
  valid? : Array[Double],
) -> Spectrum raise SpectralError {
  let n = t.length()
  let ln2 = transmission_ln(2N, 1N)
  let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
  let logs = Array::make(n, 0N)
  optical_logs(t, full, ln2, 0, n, logs)
  // Join consecutive certified steps. An index-linear section may share
  // an interval with a physically linear one. Track their relative log
  // increments as fractions, then interpolate once between the endpoints.
  let xe = grid_exponent(axis)
  let x = axis.map(fn(v) { grid_integer(v, xe) })
  let a = Array::make(n, 1N)
  let d = Array::make(n, 1N)
  let mut left = 0
  let mut common = 1N
  a[0] = logs[0]
  for i in 2..<=n {
    let last = i - 1
    if i < n &&
      (
        valid is None ||
        (
          valid is Some(readings) &&
          readings[i - 2] > 0.0 &&
          readings[last] > 0.0 &&
          readings[i] > 0.0
        )
      ) &&
      optical_steps(t[i - 2], t[last], t[i], x[last] - x[i - 2], x[i] - x[last])
      is Some((p, q)) {
      let num = a[last] * q
      let den = d[last] * p
      let g = grid_gcd(num, den)
      a[i] = num / g
      d[i] = den / g
      common = common / grid_gcd(common, d[i]) * d[i]
      continue
    }
    let end = logs[last]
    if last > left + 1 {
      let mut width = 0N
      for j in (left + 1)..<=last {
        width = width + a[j] * (common / d[j])
        a[j] = width
      }
      for j in (left + 1)..<last {
        a[j] = a[left] * (width - a[j]) + end * a[j]
        d[j] = width
      }
    }
    a[last] = end
    d[last] = 1N
    common = 1N
    left = last
  }
  let divisor = ln10 * BigInt::from_int(count)
  let y = Array::make(n, 0.0)
  for i in 0..<n {
    d[i] = d[i] * divisor
    y[i] = grid_value(a[i], d[i], 0)
  }
  spectrum(axis, y).use_fractions(a, d, 0, divisor)
}

///|
// A sparse background mask can skip several geometric steps. Accept
// their ratio only when both reduced terms have exact integer roots.
fn reference_root(v : BigInt, k : BigInt) -> BigInt? {
  if k == 1N || v == 1N {
    return Some(v)
  }
  if k >= BigInt::from_int(v.bit_length()) || v.bit_length() > 4096 {
    return None
  }
  if k == 2N {
    let root = integer_root(v)
    return if root * root == v { Some(root) } else { None }
  }
  let bits = (v.bit_length() - 1) / k.to_int() + 1
  let mut low = 1N << (bits - 1)
  let mut high = low << 1
  while low < high {
    let mid = (low + high) >> 1
    let power = mid.pow(k)
    if power == v {
      return Some(mid)
    }
    if power < v {
      low = mid + 1N
    } else {
      high = mid
    }
  }
  None
}

///|
// A constant least-squares fit in absorbance uses the geometric mean
// of the selected transmissions, even if no channel equals that mean.
// Remove common units first, then try an exact root of a bounded product.
fn geometric_reference(t : Array[BigInt], mask : Array[Bool]) -> BigInt? {
  let mut common = 0N
  let mut n = 0
  for i in 0..<t.length() {
    if mask[i] {
      common = grid_gcd(common, t[i])
      n += 1
    }
  }
  let mut product = 1N
  for i in 0..<t.length() {
    if mask[i] {
      let v = t[i] / common
      if product.bit_length() + v.bit_length() > 4097 {
        return None
      }
      product = product * v
    }
  }
  guard reference_root(product, BigInt::from_int(n)) is Some(root) else {
    return None
  }
  Some(common * root)
}

///|
// A bounded, signed exponent for private inverse grids. Decompose into
// floor(a) and a fractional phase so equal phases share the same value,
// even when the two absorbances have opposite signs.
fn inverse_fraction(
  num : BigInt,
  den : BigInt,
  ln10 : BigInt,
) -> (BigInt, BigInt) {
  let k = if num < 0N { -((-num + den - 1N) / den) } else { num / den }
  if k < -420N || k > 420N {
    return (0N, 1N)
  }
  let phase = transmission_mantissa(num - k * den, den, ln10)
  let scale = 10N.pow(k.abs())
  if k < 0N {
    (phase * scale, 1N << 192)
  } else {
    (phase, scale << 192)
  }
}

///|
// Subtracting a measured baseline b in absorbance multiplies the
// corresponding transmission by 10^b. In particular a correction on a
// distant channel must not destroy the exact inverse of an untouched one.
fn Spectrum::after_measured_baseline(
  self : Spectrum,
  input : Spectrum,
  baseline : Array[Double],
) -> Spectrum raise SpectralError {
  // Subtract each measured offset on the original calibration grid.
  // A common shift in both A and B must cancel before evaluating 10^(B-A),
  // even if the intermediate A had no physical inverse on its own.
  if input.calibration is Some(c) {
    let unit = if c.percent { 100.0 } else { 1.0 }
    let unshifted = { ..c, shift: 0N, }
    let reference = if c.slope == c.divisor {
      Some(c.reference)
    } else {
      unshifted.transmission_power(unit) catch {
        Invalid(_) | Numerical(_) => None
        err => raise err
      }
    }
    if reference is Some(t) && t.values.all(v => v >= 2.2250738585072014e-308) {
      let (v, full) = optical_grid(
        t,
        unit,
        residuals=true,
        measured=c.measured && c.slope == c.divisor,
      )
      let d = Array::make(self.length(), full)
      let e = grid_exponent(baseline)
      let scale = if e < 0 { -e } else { 0 }
      let divisor = c.divisor << scale
      let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
      for i in 0..<self.length() {
        let delta = (c.shift << scale) -
          grid_integer(baseline[i], -scale) * c.divisor
        if !delta.is_zero() {
          let (a, b) = inverse_fraction(delta, divisor, ln10)
          v[i] = v[i] * a
          d[i] = d[i] * b
        }
      }
      return self.cache_inverse(v, d, self.sample_grid(), c.percent)
    }
  }
  if input.transmission is Some(anchor) {
    return self.reconcile_transmission({ ..anchor, uniform: false, })
  }
  guard input.optical is Some(origin) else { return self }
  if origin.from_absorbance {
    return self.reconcile_transmission({
      ..transmission_reference(input),
      uniform: false,
    })
  }
  let unit = if origin.percent { 100.0 } else { 1.0 }
  let (v, full) = optical_grid(origin.input, unit, residuals=true)
  let d = Array::make(self.length(), full)
  let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
  let e = grid_exponent(baseline)
  let shift = if e > 0 { e } else { 0 }
  let divisor = 1N << (shift - e)
  for i in 0..<self.length() {
    if baseline[i] == 0.0 {
      continue
    }
    let (a, b) = inverse_fraction(
      -grid_integer(baseline[i], e) << shift,
      divisor,
      ln10,
    )
    v[i] = v[i] * a
    d[i] = d[i] * b
  }
  self.cache_inverse(v, d, self.sample_grid(), origin.percent)
}

///|
// A - B = -log10(T / Tref). Retain the ratio, rather than evaluating
// exp(log(T) - log(Tref)) independently at each channel. A fitted
// constant has one common divisor. For a varying reference use exact
// zero residuals and integer multiples of their fitted log spacing.
fn Spectrum::after_optical_background(
  self : Spectrum,
  raw : Spectrum,
  background? : (Array[Bool], Int32),
) -> Spectrum raise SpectralError {
  guard raw.optical is Some(origin) &&
    !origin.from_absorbance &&
    self.precise is Some(g) else {
    return self
  }
  let mut anchor = -1
  for i in 0..<self.length() {
    if g.values[i].is_zero() {
      anchor = i
      break
    }
  }
  let anchored = anchor >= 0
  if !anchored {
    if background is None {
      return self
    }
    anchor = 0
  }
  let a = raw.sample_grid()
  let e = if a.exponent < g.exponent { a.exponent } else { g.exponent }
  let left = g.divisor << (a.exponent - e)
  let right = a.divisor << (g.exponent - e)
  let base = a.values[anchor] * left - g.values[anchor] * right
  let gaps = Array::makei(self.length(), fn(i) {
    a.values[i] * left - g.values[i] * right - base
  })
  let mut stride = 0N
  let mut other = anchor
  for i in 0..<self.length() {
    if gaps[i].is_zero() {
      continue
    }
    stride = grid_gcd(stride, gaps[i].abs())
    if g.values[i].is_zero() &&
      (other == anchor || gaps[i].abs() < gaps[other].abs()) {
      other = i
    }
  }
  let unit = if origin.percent { 100.0 } else { 1.0 }
  let (t, full) = optical_grid(origin.input, unit) catch { _ => return self }
  if !stride.is_zero() && other == anchor {
    return self.projected_inverse(t, full, background, g, origin.percent)
  }
  let (reference, denominator) = if anchored {
    (t[anchor], 1N)
  } else {
    guard background is Some((selected, _)) && stride.is_zero() && base >= 0N else {
      return self
    }
    match geometric_reference(t, selected) {
      Some(mean) => (mean, 1N)
      None => {
        // Even an irrational reference is a SINGLE multiplier. Round it
        // once at working precision so it cannot bend a linear spectrum.
        let b = if e > 0 { base << e } else { base }
        let d = (a.divisor * g.divisor) << (if e < 0 { -e } else { 0 })
        let k = b / d
        if k > 325N {
          return self
        }
        let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
        let m = transmission_mantissa(b - k * d, d, ln10)
        (full * m, 10N.pow(k) << 192)
      }
    }
  }
  let (num, den) = if stride.is_zero() {
    (1N, 1N)
  } else {
    let k = gaps[other].abs() / stride
    let h = grid_gcd(t[anchor], t[other])
    guard reference_root(t[anchor] / h, k) is Some(p) &&
      reference_root(t[other] / h, k) is Some(q) else {
      return self.projected_inverse(t, full, background, g, origin.percent)
    }
    if gaps[other] > 0N {
      (p, q)
    } else {
      (q, p)
    }
  }
  let width = if num > den { num.bit_length() } else { den.bit_length() }
  let limit = BigInt::from_int(4096 / width)
  let v = Array::make(self.length(), 0N)
  let d = Array::make(self.length(), 1N)
  for i in 0..<self.length() {
    let k = if stride.is_zero() { 0N } else { gaps[i].abs() / stride }
    if k > limit {
      d[i] = 0N
      continue
    }
    let (p, q) = if gaps[i] < 0N { (den, num) } else { (num, den) }
    v[i] = t[i] * denominator * p.pow(k)
    d[i] = reference * q.pow(k)
  }
  self.cache_inverse(v, d, g, origin.percent)
}

///|
// Least squares is linear in the observations. In log space we can fit
// the integer multiplicities of each shared factor instead of taking a
// separate exponential at every channel. This also works when a sloped
// background misses every observation: no two zero residuals are needed.
fn Spectrum::projected_inverse(
  self : Spectrum,
  t : Array[BigInt],
  full : BigInt,
  background : (Array[Bool], Int32)?,
  residual : SampleGrid,
  percent : Bool,
  smoothing? : Int32,
) -> Spectrum raise SpectralError {
  guard background is Some((mask, degree)) else { return self }
  let axis = []
  let selected = []
  for i in 0..<t.length() {
    if mask[i] {
      axis.push(self.axis[i])
      selected.push(t[i])
    }
  }
  let factors = optical_basis(selected, full)
  if factors.is_empty() {
    return self
  }
  factors.push(2N)
  let xe = grid_exponent(self.axis)
  let x = self.axis.map(fn(v) { grid_integer(v, xe) })
  // Baseline removal gives T / fitted(T); smoothing instead gives
  // fitted(T) / full. Both use the identical linear projection in OD.
  let smooth = smoothing is Some(_)
  let window = smoothing.unwrap_or(axis.length())
  let v = if smooth { Array::make(t.length(), 1N) } else { t.copy() }
  let d = Array::make(t.length(), if smooth { full } else { 1N })
  let phase = Array::make(t.length(), 0N)
  let ln2 = transmission_ln(2N, 1N)
  let divisors = Array::make(t.length(), 1N)
  for f in factors {
    let powers = selected.map(fn(value) {
      if f == 2N {
        return BigInt::from_int(optical_parts(value).1)
      }
      let mut a = value
      let mut n = 0N
      while (a % f).is_zero() {
        a = a / f
        n = n + 1N
      }
      n
    })
    if powers.all(fn(p) { p.is_zero() }) {
      continue
    }
    // The same design matrix and grid yield the same determinant for
    // every column, including constant powers and irregular coordinates.
    for start in 0..<=(axis.length() - window) {
      let band = if window == axis.length() {
        axis
      } else {
        Array::makei(window, i => axis[start + i])
      }
      let model = moment_fit(band, [], degree, xe, start~, precise={
        values: powers,
        divisor: 1N,
        exponent: 0,
      }) catch {
        _ => return self
      }
      let divisor = model.denominator
      // A mask may only expose perfect powers, e.g. 9 instead of 3.
      // Reduce the basis once against the common exponent denominator:
      // 9^(1/4) and 9^(3/4) differ by exactly 3, not by two independent
      // rounded multipliers. No prime factorization of readings is needed.
      if f.bit_length() > 4096 {
        return self
      }
      let (base, multiplicity) = root_component(f, divisor)
      let log = optical_log(base, ln2)
      let limit = BigInt::from_int(4096 / base.bit_length())
      let left = if start == 0 { 0 } else { start + window / 2 }
      let right = if start + window == axis.length() {
        t.length()
      } else {
        start + window / 2 + 1
      }
      for i in left..<right {
        divisors[i] = divisor
        if d[i].is_zero() {
          continue
        }
        let fitted = evaluate_grid(model.coefficients, x[i]) * multiplicity
        let a = if smooth { -fitted } else { fitted }
        let r = (a % divisor + divisor) % divisor
        let whole = (a - r) / divisor
        if whole.abs() > limit {
          d[i] = 0N
          continue
        }
        if whole < 0N {
          v[i] = v[i] * base.pow(-whole)
        } else {
          d[i] = d[i] * base.pow(whole)
        }
        if !r.is_zero() {
          phase[i] = phase[i] + r * log
        }
        if d[i].bit_length() > 4096 || v[i].bit_length() > 4096 {
          d[i] = 0N
        }
      }
    }
  }
  // Only the non-rational remainder needs an exponential. Equal phases
  // receive the same multiplier, keeping ratios exact across a crop.
  let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
  for i in 0..<t.length() {
    if !d[i].is_zero() && !phase[i].is_zero() {
      let scale = divisors[i] * ln10
      let k = phase[i] / scale
      if k > 1200N {
        d[i] = 0N
        continue
      }
      v[i] = v[i] * transmission_mantissa(phase[i] % scale, scale, ln10)
      d[i] = d[i] * (10N.pow(k) << 192)
    }
  }
  self.cache_inverse(v, d, residual, percent)
}

///|
// Zero cannot be a valid inverse transmission. In the private cache
// only, mark unavailable channels with zero until a selection drops
// them. Never expose those entries, transform them, or rank them.
fn OpticalSource::incomplete(self : OpticalSource) -> Bool {
  !self.from_absorbance && self.input.values.any(fn(t) { t == 0.0 })
}

///|
fn Spectrum::cache_inverse(
  self : Spectrum,
  v : Array[BigInt],
  d : Array[BigInt],
  g : SampleGrid,
  percent : Bool,
) -> Spectrum raise SpectralError {
  let y = Array::make(self.length(), 0.0)
  for i in 0..<self.length() {
    let top = v[i]
    let bottom = d[i]
    if !bottom.is_zero() &&
      (top == bottom) == g.values[i].is_zero() &&
      (top > bottom) == (g.values[i] < 0N) &&
      (
        top <= bottom ||
        (self.values[i] < 0.0 && top.bit_length() - bottom.bit_length() <= 333)
      ) {
      let h = grid_gcd(top, bottom)
      v[i] = top / h * (if percent { 100N } else { 1N })
      d[i] = bottom / h
      let value = grid_value(v[i], d[i], 0)
      if value >= 2.2250738585072014e-308 && value <= 1.0e100 {
        y[i] = value
        continue
      }
    }
    // A remote extrapolation can exceed the inverse's range. Do not
    // invalidate an entire in-band projection because of that channel.
    v[i] = 0N
    d[i] = 1N
  }
  if y.all(fn(t) { t == 0.0 }) {
    return self
  }
  let inverse = self.with_values(y).use_fractions(v, d, 0, 1N)
  self.optical_result(inverse, from_absorbance=false, percent~)
}

///|
/// Convert absorbance to fractional or percent transmittance.
pub fn transmittance(
  input : Spectrum,
  percent~ : Bool = false,
) -> Spectrum raise SpectralError {
  if input.values.any(fn(a) { a < 0.0 }) {
    raise Invalid("physical absorbance must be nonnegative")
  }
  if input.optical is Some(origin) &&
    !origin.from_absorbance &&
    !origin.incomplete() {
    let source = origin.input
    let result = if origin.percent == percent {
      source
    } else {
      // Use the same calibrated full-scale reference as the logarithm.
      // Multiplying a pre-rounded unit reading directly by 100 can
      // otherwise make the result greater than 100 percent.
      let (t, full) = optical_grid(
        source,
        if origin.percent {
          100.0
        } else {
          1.0
        },
        measured=origin.measured,
      )
      let y = Array::make(input.length(), 0.0)
      for i in 0..<input.length() {
        if percent {
          t[i] = t[i] * 100N
        }
        y[i] = grid_value(t[i], full, 0)
        if y[i] == 0.0 {
          raise Numerical("transmittance underflow")
        }
      }
      let grid = { values: t, divisor: full, exponent: 0, }
      { ..source.with_values(y), precise: Some(grid), }
    }
    let restored = result.optical_result(
      input,
      from_absorbance=true,
      percent~,
      measured=origin.measured,
    )
    // An immediate optical round trip is also the identity for a still
    // pending dark offset. Account for a change of transmission units.
    if source.transmission is Some(anchor) &&
      result.values.all(v => v >= 2.2250738585072014e-308) {
      let converted = if origin.percent == percent {
        anchor
      } else if percent {
        { ..anchor, factor: anchor.factor * 100N, }
      } else {
        { ..anchor, divisor: anchor.divisor * 100N, }
      }
      return { ..restored, transmission: Some(converted), }
    }
    return restored
  }
  // Equal fractional absorbances differ only by exact decimal factors.
  // Express them on one grid before rounding either transmission unit.
  let peak = max_abs(input.values)
  if peak >= 326.0 {
    raise Numerical("transmittance underflow")
  }
  let limit = peak.to_int() + 1
  let ten = Array::make(limit + 1, 1N)
  for i in 1..<=limit {
    ten[i] = ten[i - 1] * 10N
  }
  let a = input.sample_grid()
  let divisor = if a.exponent < 0 {
    a.divisor << -a.exponent
  } else {
    a.divisor
  }
  let shift = if a.exponent > 0 { a.exponent } else { 0 }
  let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
  let scale = if percent { 100N } else { 1N }
  let values = Array::make(input.length(), 0N)
  let y = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let num = if a.values[i] < 0N { 0N } else { a.values[i] << shift }
    let k = num / divisor
    if k > BigInt::from_int(limit) {
      raise Numerical("transmittance underflow")
    }
    let fraction = num - k * divisor
    let mantissa = transmission_mantissa(fraction, divisor, ln10)
    values[i] = mantissa * ten[limit - k.to_int()] * scale
    y[i] = grid_value(values[i], ten[limit], -192)
    if y[i] == 0.0 {
      raise Numerical("transmittance underflow")
    }
  }
  let grid : SampleGrid = { values, divisor: ten[limit], exponent: -192, }
  let result = { ..spectrum(input.axis, y), precise: Some(grid), }
  result.optical_result(input, from_absorbance=true, percent~)
}

///|
// 10^(-f), 0 <= f < 1. Reduce the argument by 16 and then square four
// times. The alternating terms of exp(-x), x < 0.144, fall below the
// 192-bit unit before term 40. Fraction zero gives exactly one.
fn transmission_mantissa(
  fraction : BigInt,
  divisor : BigInt,
  ln10 : BigInt,
) -> BigInt {
  let mut term = 1N << 192
  if fraction.is_zero() {
    return term
  }
  let x = fraction * ln10 / (divisor << 4)
  let mut sum = term
  for i in 1..<=40 {
    term = ((term * x) >> 192) / BigInt::from_int(i)
    if term.is_zero() {
      break
    }
    sum = if i % 2 == 1 { sum - term } else { sum + term }
  }
  for _ in 0..<4 {
    sum = (sum * sum) >> 192
  }
  sum
}
