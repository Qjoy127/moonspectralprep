///|
/// Make an inclusive regular grid; caller explicitly chooses axis units.
pub fn regular_axis(
  start : Double,
  stop : Double,
  count : Int32,
) -> Array[Double] raise SpectralError {
  finite(start, "grid start")
  finite(stop, "grid stop")
  if count < 3 || count > 65536 {
    raise Budget("grid count must lie in [3,65536]")
  }
  if stop <= start {
    raise Invalid("grid endpoints must increase")
  }
  if start.abs() > 1.0e100 || stop.abs() > 1.0e100 {
    raise Invalid("grid magnitude exceeds 1e100")
  }
  // Round each physical coordinate once, not the pitch before multiplying.
  let e = grid_exponent([start, stop])
  let a = grid_integer(start, e)
  let delta = grid_integer(stop, e) - a
  let intervals = BigInt::from_int(count - 1)
  let result = Array::make(count, start)
  let mut numerator = a * intervals
  for i in 1..<(count - 1) {
    numerator = numerator + delta
    result[i] = grid_value(numerator, intervals, e)
  }
  result[count - 1] = stop
  for i in 1..<count {
    if result[i] <= result[i - 1] {
      raise Numerical("requested grid spacing is below coordinate precision")
    }
  }
  result
}

///|
fn lower_segment(axis : Array[Double], x : Double) -> Int32 {
  let mut low = 0
  let mut high = axis.length() - 1
  while high - low > 1 {
    let mid = low + (high - low) / 2
    if axis[mid] <= x {
      low = mid
    } else {
      high = mid
    }
  }
  low
}

///|
// Use the same exact endpoint arithmetic as partial-band integration.
// Even the nearer distance can round away a small offset near a crossing.
fn segment_value(
  input : Spectrum,
  i : Int32,
  x : Double,
) -> Double raise SpectralError {
  let a = input.axis[i]
  let b = input.axis[i + 1]
  let u = input.values[i]
  let v = input.values[i + 1]
  if x == a || u == v {
    return u
  }
  if x == b {
    return v
  }
  let xe = grid_exponent([a, b, x])
  let ye = grid_exponent([u, v])
  let left = grid_integer(a, xe)
  let right = grid_integer(b, xe)
  let t = grid_integer(x, xe)
  let numerator = (right - t) * grid_integer(u, ye) +
    (t - left) * grid_integer(v, ye)
  grid_value(numerator, right - left, ye)
}

///|
// All intervals in one table use the same physical coordinate grid. A
// finer target grid changes the integer slope's unit but not the line.
fn GridPolynomial::on_grid(self : GridPolynomial, xe : Int32) -> GridPolynomial {
  if xe >= self.x_exp || self.coefficients.length() == 1 {
    return self
  }
  let shift = self.x_exp - xe
  {
    ..self,
    coefficients: [self.coefficients[0] << shift, self.coefficients[1]],
    x_exp: xe,
    y_exp: self.y_exp - shift,
  }
}

///|
fn Spectrum::projected_band(
  self : Spectrum,
  lo : Int32,
  hi : Int32,
) -> GridPolynomial? {
  if self.projection is Some(_) || self.lines.is_empty() {
    return self.projection
  }
  guard self.lines[lo] is Some(line) else { return None }
  for j in (lo + 1)..<hi {
    guard self.lines[j] is Some(next) && same_projection(line, next) else {
      return None
    }
  }
  Some(line)
}

///|
// A compact certificate for each original interval. Comparing slopes
// and intercepts exactly avoids classifying a small kink as a straight line.
fn Spectrum::interval_lines(self : Spectrum) -> Array[GridPolynomial?] {
  // A gap is an interval across a previous kink. On the *current*
  // sample grid it is again a line between the two retained samples.
  if !self.lines.is_empty() && self.lines.all(fn(p) { p is Some(_) }) {
    return self.lines
  }
  let xe = grid_exponent(self.axis)
  let grid = self.sample_grid()
  let ye = grid.exponent
  Array::makei(self.length() - 1, fn(i) {
    if !self.lines.is_empty() && self.lines[i] is Some(p) {
      return Some(p)
    }
    let a = grid_integer(self.axis[i], xe)
    let dx = grid_integer(self.axis[i + 1], xe) - a
    let u = grid.values[i]
    let dy = grid.values[i + 1] - u
    // A flat interval has no dependence on its width. Do not import
    // unrelated coordinate factors into a downstream batch average.
    let c = if dy.is_zero() { [u] } else { [u * dx - a * dy, dy] }
    Some({
      coefficients: c,
      denominator: if dy.is_zero() {
        grid.divisor
      } else {
        dx * grid.divisor
      },
      x_exp: xe,
      y_exp: ye,
    })
  })
}

///|
/// Linear interpolation within the measured domain; extrapolation is refused.
pub fn interpolate(input : Spectrum, x : Double) -> Double raise SpectralError {
  finite(x, "interpolation coordinate")
  if x < input.axis[0] || x > input.axis[input.length() - 1] {
    raise Invalid("interpolation would extrapolate")
  }
  if input.projection is Some(p) && p.coefficients.length() == 2 {
    return p.at(x)
  }
  let i = lower_segment(input.axis, x)
  if !input.lines.is_empty() && input.lines[i] is Some(line) {
    return line.at(x)
  }
  if input.precise is Some(_) || input.projection is Some(_) {
    let xe = grid_exponent([input.axis[i], input.axis[i + 1], x])
    let a = grid_integer(input.axis[i], xe)
    let b = grid_integer(input.axis[i + 1], xe)
    let t = grid_integer(x, xe)
    let (u, v, divisor, e) = match input.projection {
      Some(p) => {
        let ordinate = fn(j : Int32) {
          evaluate_grid(p.coefficients, grid_integer(input.axis[j], p.x_exp))
        }
        (ordinate(i), ordinate(i + 1), p.denominator, p.y_exp)
      }
      None => {
        let g = input.sample_grid()
        (g.values[i], g.values[i + 1], g.divisor, g.exponent)
      }
    }
    return grid_value((b - t) * u + (t - a) * v, (b - a) * divisor, e)
  }
  segment_value(input, i, x)
}

///|
/// Two-pointer resampling in O(n+m), with owned axis and intensity arrays.
pub fn resample(
  input : Spectrum,
  axis : Array[Double],
) -> Spectrum raise SpectralError {
  let sampled = resample_values(input, axis)
  let result = if input.calibration is Some(c) {
    c.resample_reference(sampled) catch {
      Invalid(_) | Numerical(_) => sampled
      err => raise err
    }
  } else {
    sampled
  }
  if result.calibration is Some(c) && c.measured {
    let restored = result.restore_measurements(c)
    return {
      ..restored,
      optical: resample_optical(input, axis, result).optical,
    }
  }
  resample_optical(input, axis, result)
}

///|
// A sparse selection can bring exact geometric steps together that
// previously belonged to different logarithm tables. Rebuild only for
// measured knots, never by exponentiating a synthetic response.
fn Spectrum::restore_measurements(
  self : Spectrum,
  c : OpticalCalibration,
) -> Spectrum {
  let restored = try {
    let a = measured_absorbance(
      c.reference,
      if c.percent {
        100.0
      } else {
        1.0
      },
    )
    a.map_sections(c.slope, 0, c.shift, 0, c.divisor)
  } catch {
    _ => return self
  }
  if restored.values != self.values {
    return self
  }
  {
    ..self,
    precise: restored.precise,
    projection: restored.projection,
    lines: restored.lines,
  }
}

///|
fn resample_optical(
  input : Spectrum,
  axis : Array[Double],
  result : Spectrum,
) -> Spectrum raise SpectralError {
  if input.transmission is Some(anchor) {
    // Linear interpolation commutes with an affine map in transmission,
    // not in absorbance. Resample the uncorrected transmission as well.
    let source = resample(anchor.source, axis)
    return result.reconcile_transmission({ ..anchor, source, })
  }
  guard input.optical is Some(origin) else { return result }
  // Selecting channels commutes with pointwise optical conversion. Linear
  // interpolation does not commute with a logarithm or an exponential
  // except on a plateau. Check both grids: two distinct source samples
  // can have the same rounded transmission, but need not form a plateau.
  let before = origin.input.sample_grid().values
  let after = input.sample_grid().values
  let mut j = 0
  // A far, discarded extrapolation may have no representable inverse.
  // Only the knots and interpolation brackets actually used by this mesh
  // have to admit the change of optical units.
  let usable = fn(k : Int32) {
    if origin.from_absorbance {
      input.values[k] >= 2.2250738585072014e-308 &&
      origin.input.values[k] >= 0.0
    } else {
      origin.input.values[k] >= 2.2250738585072014e-308 &&
      input.values[k] >= 0.0
    }
  }
  let mut supported = true
  let mut kept = 0
  let indices = Array::make(axis.length(), -1)
  for i in 0..<axis.length() {
    while input.axis[j] < axis[i] {
      j += 1
    }
    if !usable(j) || (input.axis[j] != axis[i] && !usable(j - 1)) {
      supported = false
    }
    if input.axis[j] == axis[i] ||
      (j > 0 && before[j - 1] == before[j] && after[j - 1] == after[j]) {
      indices[i] = j
      kept += 1
    }
  }
  if origin.from_absorbance && kept < axis.length() && supported {
    let selected = resampled_absorbance(origin.input, input, result)
    return { ..result, optical: Some({ ..origin, input: selected, }), }
  }
  if !origin.from_absorbance && kept < axis.length() {
    let selected = resampled_transmission(
      origin.input,
      result,
      indices,
      origin.percent,
    ) catch {
      Invalid(_) | Numerical(_) => return result
      error => raise error
    }
    return {
      ..result,
      optical: Some({ ..origin, input: selected, measured: false, }),
    }
  }
  if kept == 0 {
    return result
  }
  let selected = if kept == axis.length() {
    resample(origin.input, axis)
  } else {
    // Cropping can insert one or both endpoints. Recompute the inverse
    // there, keeping the actual interior observations intact. A valid
    // resampling never depends on the optional inverse being in range.
    let measured = measured_absorbance(
      result,
      if origin.percent {
        100.0
      } else {
        1.0
      },
      partial=true,
      measured=origin.measured,
    )
    measured.recover_channels(origin.input, indices)
  }
  let output = { ..result, optical: Some({ ..origin, input: selected, }), }
  if result.calibration is None &&
    kept == axis.length() &&
    output.measured_calibration() is Some(c) {
    return output.restore_measurements(c)
  }
  output
}

///|
// Interpolate on the absorbance axis, not the original transmission axis.
// Undo the affine map on the unrounded grid at the new coordinates, then
// reconstruct only new channels by the same geometric interpolation as
// uncalibrated absorbance. Knot selection needs no logarithm or power.
fn OpticalCalibration::resample_reference(
  self : OpticalCalibration,
  sampled : Spectrum,
) -> Spectrum raise SpectralError {
  let source = self.reference
  let indices = Array::make(sampled.length(), -1)
  let mut j = 0
  for i in 0..<sampled.length() {
    while source.axis[j] < sampled.axis[i] {
      j += 1
    }
    if source.axis[j] == sampled.axis[i] {
      indices[i] = j
    }
  }
  let reference = if indices.contains(-1) {
    let g = sampled.sample_grid()
    let e = if g.exponent < 0 { g.exponent } else { 0 }
    let factor = self.divisor << (g.exponent - e)
    let shift = (self.shift * g.divisor) << -e
    let divisor = self.slope.abs() * g.divisor
    let values = g.values.map(v => {
      if self.slope < 0N {
        shift - v * factor
      } else {
        v * factor - shift
      }
    })
    let y = values.map(v => grid_value(v, divisor, e))
    let original = {
      ..sampled.with_values(y),
      precise: Some({ values, divisor, exponent: e, }),
    }
    resampled_transmission(source, original, indices, self.percent)
  } else {
    resample_values(source, sampled.axis)
  }
  if reference.values.contains(0.0) {
    return sampled
  }
  {
    ..sampled,
    calibration: Some({
      ..self,
      reference,
      measured: self.measured && !indices.contains(-1),
    }),
  }
}

///|
// Distinct endpoint ratios can still produce the same irrational scale:
// sqrt(16 * 50) == 2 * sqrt(10 * 20). Compare weighted products on a
// common exponent and accept only an EXACT rational quotient of roots.
// Never merge nearby measurements based on their floating point values.
fn geometric_factor(
  roots : Array[(BigInt, BigInt, BigInt, BigInt)],
  a : BigInt,
  b : BigInt,
  p : BigInt,
  q : BigInt,
  observed : BigInt,
  scale : BigInt,
) -> (BigInt, BigInt) {
  let h = grid_gcd(observed, scale)
  let v = observed / h
  let d = scale / h
  // a <= b. The weight can have a very large denominator on irregular
  // axes. Bound every power before materializing any product.
  if q > 4096N || b.bit_length() > 4096 / q.to_int() {
    return (v, d)
  }
  let rad = a.pow(q - p) * b.pow(p)
  for root in roots {
    let (other, order, num, den) = root
    let unit = grid_gcd(q, order)
    let l = order / unit
    let r = q / unit
    if rad.bit_length() > 4096 / l.to_int() ||
      other.bit_length() > 4096 / r.to_int() {
      continue
    }
    let x = rad.pow(l)
    let y = other.pow(r)
    let g = optical_gcd(x, y)
    let degree = q * l
    if reference_root(x / g, degree) is Some(u) &&
      reference_root(y / g, degree) is Some(w) {
      let top = num * u
      let bottom = den * w
      let common = grid_gcd(top, bottom)
      return (top / common, bottom / common)
    }
  }
  // Keep the lookup cost independent of spectrum length. Repeated exact
  // phases are already covered by the caller's per-spectrum table.
  if roots.length() < 8 {
    roots.push((rad, q, v, d))
  } else {
    for i in 1..<8 {
      roots[i - 1] = roots[i]
    }
    roots[7] = (rad, q, v, d)
  }
  (v, d)
}

///|
// Interpolation in absorbance is a weighted geometric mean in transmission.
// At weight p/q, write the endpoints as h*a and h*b with coprime a,b.
// The mean is rational exactly when a and b are both perfect q-th powers.
// Work on the same grid as the retained knots, including for a wholly new
// target mesh. For inexact roots share the multiplier across scaled pairs.
fn resampled_transmission(
  source : Spectrum,
  result : Spectrum,
  indices : Array[Int32],
  percent : Bool,
) -> Spectrum raise SpectralError {
  let t = source.sample_grid()
  // Signed residuals are allowed while building the private inverse.
  // An invalid public conversion on one knot should not discard the
  // geometric means of other brackets before a later crop.
  let g = result.sample_grid()
  let shift = if g.exponent > 0 { g.exponent } else { 0 }
  let divisor = g.divisor << (shift - g.exponent)
  let ln10 = 3N * transmission_ln(2N, 1N) + transmission_ln(5N, 4N)
  let e = if t.exponent < 0 { t.exponent } else { 0 }
  let values = Array::make(result.length(), 0N)
  let divisors = Array::make(result.length(), t.divisor)
  let phases : Map[(BigInt, BigInt, BigInt, BigInt), (BigInt, BigInt)] = Map([])
  let roots = []
  let y = Array::make(result.length(), 0.0)
  let mut j = 0
  for i in 0..<result.length() {
    let k = indices[i]
    if k >= 0 {
      values[i] = t.values[k] << (t.exponent - e)
      y[i] = source.values[k]
      continue
    }
    let x = result.axis[i]
    while source.axis[j] < x {
      j += 1
    }
    let (lo, hi) = if t.values[j - 1] <= t.values[j] {
      (j - 1, j)
    } else {
      (j, j - 1)
    }
    if t.values[lo] <= 0N ||
      result.values[i] < -98.0 ||
      result.values[i] > 309.0 {
      continue
    }
    let xe = grid_exponent([x, source.axis[lo], source.axis[hi]])
    let u = grid_integer(source.axis[lo], xe)
    let span = (grid_integer(source.axis[hi], xe) - u).abs()
    let offset = (grid_integer(x, xe) - u).abs()
    let step = grid_gcd(span, offset)
    let p = offset / step
    let q = span / step
    let h = grid_gcd(t.values[lo], t.values[hi])
    let a = t.values[lo] / h
    let b = t.values[hi] / h
    if a != b &&
      reference_root(a, q) is Some(ra) &&
      reference_root(b, q) is Some(rb) {
      values[i] = (h * ra.pow(q - p) * rb.pow(p)) << (t.exponent - e)
    } else {
      let key = (a, b, p, q)
      let (v, d) = match phases.get(key) {
        Some(pair) => pair
        None => {
          let (top, bottom) = inverse_fraction(
            g.values[i] << shift,
            divisor,
            ln10,
          )
          let unit = if percent { 100N } else { 1N }
          let pair = geometric_factor(roots, a, b, p, q, top * unit, bottom * h)
          phases[key] = pair
          pair
        }
      }
      let common = grid_gcd(h, d)
      values[i] = (v * (h / common)) << -e
      divisors[i] = d / common
    }
    y[i] = grid_value(values[i], divisors[i], e)
    if y[i] < 2.2250738585072014e-308 || y[i] > 1.0e100 {
      y[i] = 0.0
      values[i] = 0N
      divisors[i] = 1N
    }
  }
  result.with_values(y).use_fractions(values, divisors, e, t.divisor)
}

///|
// On a common integer grid, equality after removing powers of ten is
// an exact certificate of an integral absorbance offset. A public Double
// comparison here would merge distinct, nearly coincident transmissions.
fn transmission_key(value : BigInt) -> (BigInt, Int32) {
  let mut v = value
  let mut k = 0
  if v > 0N {
    while (v % 10000000000000000N).is_zero() {
      v = v / 10000000000000000N
      k += 16
    }
    while (v % 10N).is_zero() {
      v = v / 10N
      k += 1
    }
  }
  (v, k)
}

///|
// Interpolate in transmission, not in absorbance. With a <= b, the
// inverse of (1-w)*10^-a + w*10^-b is a + C(w,b-a). Equal gaps with
// equal weights must share the same correction even when a changes.
// Keep a and C separate until the final grid is assembled.
fn resampled_absorbance(
  original : Spectrum,
  transmission : Spectrum,
  result : Spectrum,
) -> Spectrum raise SpectralError {
  let axis = result.axis
  let g = original.sample_grid()
  let t = transmission.sample_grid()
  let r = result.sample_grid()
  let common = grid_gcd(t.divisor, r.divisor)
  let unit = if t.exponent < r.exponent { t.exponent } else { r.exponent }
  let left = (r.divisor / common) << (t.exponent - unit)
  let right = (t.divisor / common) << (r.exponent - unit)
  let levels : Map[BigInt, (Int32, Int32, Int32)] = Map([])
  for j in 0..<t.values.length() {
    if transmission.values[j] < 2.2250738585072014e-308 ||
      original.values[j] < 0.0 {
      continue
    }
    let (key, power) = transmission_key(t.values[j] * left)
    levels[key] = (j, power, -1)
  }
  let base = Array::make(axis.length(), 0N)
  let decades = Array::make(axis.length(), 0)
  // A pair of reduced integers describes the transmission ratio before
  // taking its log. Use one ratio per exact (absorbance gap, weight).
  // Repeated phases then share a correction even for fractional gaps.
  let phase : Map[(BigInt, BigInt, BigInt), Int32] = Map([])
  let ratios : Array[BigInt] = []
  let shift = Array::make(axis.length(), -1)
  let mut full = 1N
  let mut j = 0
  for i in 0..<axis.length() {
    while original.axis[j] < axis[i] {
      j += 1
    }
    if axis[i] == original.axis[j] || g.values[j - 1] == g.values[j] {
      base[i] = g.values[j]
      continue
    }
    // An inserted point can hit a known level from a different segment,
    // including after a previous resampling. Reuse its exact inverse
    // rather than independently evaluating the same logarithm twice.
    let (key, power) = transmission_key(r.values[i] * right)
    if !key.is_zero() && levels.get(key) is Some((at, old_power, correction)) {
      base[i] = g.values[at]
      decades[i] = old_power - power
      shift[i] = correction
      continue
    }
    let (lo, hi) = if g.values[j - 1] < g.values[j] {
      (j - 1, j)
    } else {
      (j, j - 1)
    }
    base[i] = g.values[lo]
    let gap = g.values[hi] - base[i]
    let e = grid_exponent([original.axis[lo], original.axis[hi], axis[i]])
    let a = grid_integer(original.axis[lo], e)
    let b = grid_integer(original.axis[hi], e)
    let x = grid_integer(axis[i], e)
    let width = (b - a).abs()
    let distance = (x - a).abs()
    let factor = grid_gcd(distance, width)
    let position = (gap, distance / factor, width / factor)
    shift[i] = match phase.get(position) {
      Some(idx) => idx
      None => {
        let idx = ratios.length()
        let u = t.values[lo] * left
        let v = r.values[i] * right
        let d = grid_gcd(u, v)
        let numerator = u / d
        let denominator = v / d
        ratios.push(numerator)
        ratios.push(denominator)
        if numerator > full {
          full = numerator
        }
        if denominator > full {
          full = denominator
        }
        phase[position] = idx
        idx
      }
    }
    // Two new points, even on different slopes, may meet at a level
    // that did not appear among the measured channels.
    levels[key] = (lo, power, shift[i])
  }
  // Factor the ratios together. For example, the two corrections for
  // 1 -> 1/4 and 1/10 -> 1/16 must differ by exactly the amount needed
  // for the intermediate 1/4 to lie on the absorbance chord.
  let ln2 = transmission_ln(2N, 1N)
  let ln10 = 3N * ln2 + transmission_ln(5N, 4N)
  let logs = Array::make(ratios.length(), 0N)
  if !ratios.is_empty() {
    optical_logs(ratios, full, ln2, 0, ratios.length(), logs)
  }
  let gcd = grid_gcd(g.divisor, ln10)
  let divisor = g.divisor * (ln10 / gcd)
  let e = if g.exponent < 0 { g.exponent } else { 0 }
  let a_scale = (ln10 / gcd) << (g.exponent - e)
  let c_scale = (g.divisor / gcd) << -e
  let y = Array::make(axis.length(), 0.0)
  for i in 0..<axis.length() {
    let k = shift[i]
    let change = if k < 0 { 0N } else { logs[k + 1] - logs[k] }
    let delta = BigInt::from_int(decades[i]) * ln10 + change
    base[i] = base[i] * a_scale + delta * c_scale
    y[i] = grid_value(base[i], divisor, e)
  }
  let grid = { values: base, divisor, exponent: e, }
  { ..spectrum(axis, y), precise: Some(grid), }
}

///|
fn resample_values(
  input : Spectrum,
  axis : Array[Double],
) -> Spectrum raise SpectralError {
  if axis.length() < 3 || axis.length() > 65536 {
    raise Budget("resampling needs 3..65536 coordinates")
  }
  for i in 0..<axis.length() {
    finite(axis[i], "resampling coordinate")
    if i > 0 && axis[i] <= axis[i - 1] {
      raise Invalid("resampling axis must increase")
    }
  }
  if axis[0] < input.axis[0] ||
    axis[axis.length() - 1] > input.axis[input.length() - 1] {
    raise Invalid("resampling would extrapolate")
  }
  // Linear interpolation preserves a line even between original knots.
  // Refine its x unit before evaluating newly inserted coordinates.
  if input.shape() is Some(p) && p.coefficients.length() == 2 {
    return p.on_grid(grid_exponent(axis)).sample(axis)
  }
  let output = Array::make(axis.length(), 0.0)
  let mut at_knots = true
  let mut segment = 0
  let source = input.interval_lines()
  let xe = grid_exponent(axis)
  let lines : Array[GridPolynomial?] = []
  let points : Array[GridPolynomial?] = []
  for i in 0..<axis.length() {
    // At an interior knot the next interval starts on its right.
    if i > 0 && input.axis[segment + 1] == axis[i - 1] {
      segment = segment + 1
    }
    let mut line = source[segment]
    while segment + 2 < input.length() && input.axis[segment + 1] < axis[i] {
      segment = segment + 1
      if line is Some(p) && source[segment] is Some(q) && same_projection(p, q) {
        continue
      }
      line = None
    }
    if i > 0 {
      lines.push(line.map(fn(p) { p.on_grid(xe) }))
    }
    if axis[i] != input.axis[segment] && axis[i] != input.axis[segment + 1] {
      at_knots = false
    }
    points.push(source[segment].map(fn(p) { p.on_grid(xe) }))
    output[i] = match source[segment] {
      Some(p) => p.at(axis[i])
      None => segment_value(input, segment, axis[i])
    }
  }
  let result = spectrum(axis, output)
  // Equal rounded readings can hide a real peak or slope. Keep the
  // samples, not a higher-order fit that may be constant on this subset.
  if at_knots && input.projection is Some(p) {
    if output.all(fn(v) { v == output[0] }) {
      return {
        ..result,
        precise: Some({
          values: p.numerators(axis),
          divisor: p.denominator,
          exponent: p.y_exp,
        }),
      }
    }
    return { ..result, projection: input.projection, }
  }
  if at_knots && input.precise is Some(g) {
    let selected = axis.map(fn(x) {
      let j = lower_segment(input.axis, x)
      if x == input.axis[j] {
        g.values[j]
      } else {
        g.values[j + 1]
      }
    })
    return { ..result, precise: Some({ ..g, values: selected, }), }
  }
  if at_knots && input.lines.is_empty() {
    return result
  }
  let pieces = { ..result, lines, }
  if pieces.projected_band(0, axis.length() - 1) is Some(p) {
    return p.sample(axis)
  }
  pieces.retain_grid(points)
}

///|
fn validate_crop_bounds(
  left : Double,
  right : Double,
) -> Unit raise SpectralError {
  finite(left, "crop left")
  finite(right, "crop right")
  if left.abs() > 1.0e100 || right.abs() > 1.0e100 {
    raise Invalid("crop endpoints outside supported coordinates")
  }
  if left >= right {
    raise Invalid("crop endpoints must increase")
  }
  // The closed interval must fit two endpoints and at least one interior
  // sample. Across zero, either signed zero denotes the same coordinate.
  let successor = if left == 0.0 {
    1UL.reinterpret_as_double()
  } else if left < 0.0 {
    (left.reinterpret_as_uint64() - 1UL).reinterpret_as_double()
  } else {
    (left.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  }
  if successor >= right {
    raise Invalid("crop interval has no representable interior coordinate")
  }
}

///|
/// Crop to a closed interval, inserting interpolated endpoints when needed.
/// At least three distinct coordinates must remain.
pub fn crop(
  input : Spectrum,
  left : Double,
  right : Double,
) -> Spectrum raise SpectralError {
  validate_crop_bounds(left, right)
  let axis = [left]
  if left < input.axis[0] || right > input.axis[input.length() - 1] {
    raise Invalid("crop would extrapolate")
  }
  for i in 0..<input.length() {
    if input.axis[i] > left && input.axis[i] < right {
      axis.push(input.axis[i])
    }
  }
  axis.push(right)
  if axis.length() < 3 {
    raise Invalid("crop needs at least one interior sample")
  }
  resample(input, axis)
}

///|
/// Relative spacing tolerance is measured against mean spacing.
pub fn is_uniform_axis(
  input : Spectrum,
  tolerance~ : Double = 1.0e-6,
) -> Bool raise SpectralError {
  finite(tolerance, "spacing tolerance")
  if tolerance < 0.0 || tolerance > 1.0 {
    raise Invalid("spacing tolerance outside [0,1]")
  }
  // Compare |intervals * gap - span| with tolerance * span. Rounding
  // the average gap first can change both sides of this decision.
  let e = grid_exponent(input.axis)
  let f = grid_exponent([tolerance])
  let count = BigInt::from_int(input.length() - 1)
  let mut previous = grid_integer(input.axis[0], e)
  let span = grid_integer(input.axis[input.length() - 1], e) - previous
  let limit = span * grid_integer(tolerance, f)
  for i in 1..<input.length() {
    let x = grid_integer(input.axis[i], e)
    if (count * (x - previous) - span).abs() << -f > limit {
      return false
    }
    previous = x
  }
  true
}
