///|
// A finite binary64 value is an integer times a power of two. Use a common
// grid only for operations where rounding *before* subtraction changes the
// answer. No decimal conversion, tolerances or external arithmetic library.
fn binary_parts(x : Double) -> (UInt64, Int32) {
  let bits = x.abs().reinterpret_as_uint64()
  let field = (bits >> 52).to_int()
  let fraction = bits & 0xfffffffffffffUL
  if field == 0 {
    (fraction, -1074)
  } else {
    (fraction | 0x10000000000000UL, field - 1075)
  }
}

///|
fn grid_exponent(values : Array[Double]) -> Int32 {
  let mut e = 1024
  for v in values {
    if v != 0.0 {
      let (bits, scale) = binary_parts(v)
      let power = scale + bits.ctz()
      if power < e {
        e = power
      }
    }
  }
  if e == 1024 {
    0
  } else {
    e
  }
}

///|
fn grid_integer(x : Double, e : Int32) -> BigInt {
  if x == 0.0 {
    return 0N
  }
  let (bits, scale) = binary_parts(x)
  let value = if scale < e {
    BigInt::from_uint64(bits >> (e - scale))
  } else {
    BigInt::from_uint64(bits) << (scale - e)
  }
  if x < 0.0 {
    -value
  } else {
    value
  }
}

///|
// Round (numerator / positive denominator) * 2^exponent once. Work in
// units of the destination ulp, including ties, carries and subnormals.
fn grid_value(
  numerator : BigInt,
  denominator : BigInt,
  exponent : Int32,
) -> Double raise SpectralError {
  if numerator.is_zero() {
    return 0.0
  }
  let a = numerator.abs()
  let diff = a.bit_length() - denominator.bit_length()
  let below = if diff >= 0 {
    a < denominator << diff
  } else {
    a << -diff < denominator
  }
  let power = diff + exponent - (if below { 1 } else { 0 })
  if power > 1023 {
    raise Numerical("result exceeds floating point range")
  }
  let field = if power < -1022 { 0 } else { power + 1022 }
  let shift = exponent + 1074 - field
  let n = if shift > 0 { a << shift } else { a }
  let d = if shift < 0 { denominator << -shift } else { denominator }
  let q = n / d
  let twice = (n - q * d) << 1
  let mantissa = q.to_uint64()
  let up = twice > d || (twice == d && (mantissa & 1UL) == 1UL)
  let bits = (field.to_uint64() << 52) + mantissa + (if up { 1UL } else { 0UL })
  let result = bits.reinterpret_as_double()
  if result.is_inf() {
    raise Numerical("rounded value overflow")
  }
  if numerator < 0N {
    -result
  } else {
    result
  }
}

///|
// Unlike a polynomial, this representation imposes no shape on data.
// Keep a common denominator through calibration, normalization and MSC.
priv struct SampleGrid {
  values : Array[BigInt]
  exponent : Int32
  divisor : BigInt
}

///|
fn Spectrum::sample_grid(self : Spectrum) -> SampleGrid {
  if self.projection is Some(p) {
    return {
      values: p.numerators(self.axis),
      exponent: p.y_exp,
      divisor: p.denominator,
    }
  }
  if self.precise is Some(g) {
    return g
  }
  let e = grid_exponent(self.values)
  {
    values: self.values.map(fn(y) { grid_integer(y, e) }),
    exponent: e,
    divisor: 1N,
  }
}

///|
// Limit a shared response grid when combining varying source fractions.
fn common_divisor(left : BigInt, right : BigInt) -> BigInt? {
  if left == right {
    return Some(left)
  }
  let a = grid_gcd(left, right)
  let lcm = left / a * right
  if lcm.bit_length() > 4096 {
    None
  } else {
    Some(lcm)
  }
}

///|
fn grid_gcd(left : BigInt, right : BigInt) -> BigInt {
  let mut a = left
  let mut b = right
  while !b.is_zero() {
    let r = a % b
    a = b
    b = r
  }
  a
}

///|
// Select exact fractions in increasing bit-width groups. Take a whole
// group or none of it; a distant mesh or a reversal cannot choose winners
// by traversal order. The number of groups is bounded independently of
// sample count. A zero denominator marks a channel whose exact sum did
// not fit. Other excluded fractions still carry guard bits: substituting
// the public Double here can discard a peak on a large constant offset.
fn Spectrum::use_fractions(
  self : Spectrum,
  values : Array[BigInt],
  denominators : Array[BigInt],
  unit : Int32,
  reserved : BigInt,
  predictions? : Array[GridPolynomial?],
) -> Spectrum {
  let groups : Array[BigInt?] = Array::make(4097, Some(1N))
  for d in denominators {
    let k = d.bit_length()
    if k > 4096 || d <= 1N {
      continue
    }
    if groups[k] is Some(g) {
      groups[k] = common_divisor(g, d)
    }
  }
  let mut divisor = reserved
  for group in groups {
    guard group is Some(d) && d != 1N else { continue }
    if common_divisor(divisor, d) is Some(next) {
      divisor = next
    }
  }
  let e = grid_exponent(self.values)
  let mut exponent = if e < unit { e } else { unit }
  let excluded = fn(d : BigInt) { !d.is_zero() && !(divisor % d).is_zero() }
  if denominators.any(excluded) {
    // On a shifted edge, many predictions come from one polynomial.
    // Round its coefficients, not each point, so the highest derivative
    // is still constant. Allow for every power of the integer abscissa.
    let mut growth = 0
    if predictions is Some(points) {
      for i in 0..<points.length() {
        guard points[i] is Some(p) && excluded(denominators[i]) else {
          continue
        }
        let x = grid_integer(self.axis[i], p.x_exp)
        let bits = x.abs().bit_length() * (p.coefficients.length() - 1)
        if bits > growth {
          growth = bits
        }
      }
    }
    exponent = exponent - 160 - growth
  }
  for i in 0..<values.length() {
    let d = denominators[i]
    values[i] = if d.is_zero() {
      grid_integer(self.values[i], exponent) * divisor
    } else if !excluded(d) {
      (values[i] * (divisor / d)) << (unit - exponent)
    } else {
      let nearest = fn(v : BigInt, den : BigInt) {
        let a = (v.abs() + den / 2N) / den
        if v < 0N {
          -a
        } else {
          a
        }
      }
      let v = if predictions is Some(points) && points[i] is Some(p) {
        let scale = divisor << (p.y_exp - exponent)
        let c = p.coefficients.map(a => nearest(a * scale, p.denominator))
        evaluate_grid(c, grid_integer(self.axis[i], p.x_exp))
      } else {
        nearest((values[i] * divisor) << (unit - exponent), d)
      }
      // A tie at a public rounding boundary must keep the same reading.
      let same = try grid_value(v, divisor, exponent) == self.values[i] catch {
        _ => false
      }
      if same {
        v
      } else {
        grid_integer(self.values[i], exponent) * divisor
      }
    }
  }
  { ..self, precise: Some({ values, divisor, exponent, }), lines: [], }
}

///|
// On a dense irregular target even the relative spans of the straight
// runs can have incompatible denominators. Reserve one coordinate span
// of guard bits so rounding a slope *once* still leaves at least 128
// guard bits at the far end. Never round all the interior points apart.
fn Spectrum::compact_runs(
  self : Spectrum,
  source_unit : Int32,
  values : Array[BigInt],
  denominators : Array[BigInt],
  runs : Array[(Int32, Int32)],
) -> Spectrum {
  let n = self.length()
  let xe = grid_exponent(self.axis)
  let coordinate = fn(i : Int32) { grid_integer(self.axis[i], xe) }
  let guard_bits = 128 + (coordinate(n - 1) - coordinate(0)).bit_length()
  let unit = source_unit - guard_bits
  for i in 0..<n {
    values[i] = values[i] << guard_bits
  }
  let nearest = fn(v : BigInt, d : BigInt) {
    let a = (v.abs() + d / 2N) / d
    if v < 0N {
      -a
    } else {
      a
    }
  }
  let mut divisor = 1N
  for run in runs {
    let (left, last) = run
    // At a shared knot, reuse the endpoint already committed by the
    // preceding interval; it is common to both physical lines.
    let a = nearest(values[left], denominators[left])
    let dy = nearest(values[last], denominators[last]) - a
    let x0 = coordinate(left)
    let dx = coordinate(last) - x0
    let g = grid_gcd(dy.abs(), dx)
    let base = dx / g
    let mut factor = base
    for i in (left + 1)..<last {
      factor = grid_gcd(factor, coordinate(i) - x0)
      if factor == 1N {
        break
      }
    }
    let reduced = base / factor
    let (d, slope, stride, next) = match common_divisor(divisor, reduced) {
      Some(next) =>
        // For a uniform mesh this denominator divides the run length.
        (reduced, dy / g, factor, next)
      None => (1N, nearest(dy, dx), 1N, divisor)
    }
    let sample = fn(i : Int32) { a * d + (coordinate(i) - x0) / stride * slope }
    // A tie must not change even one of the publicly visible samples.
    let mut consistent = true
    for i in left..<=last {
      let same = try grid_value(sample(i), d, unit) == self.values[i] catch {
        _ => false
      }
      if !same {
        consistent = false
        break
      }
    }
    if consistent {
      for i in left..<=last {
        values[i] = sample(i)
        denominators[i] = d
      }
      divisor = next
    }
  }
  self.use_fractions(values, denominators, unit, divisor)
}

///|
// Distinct interpolation intervals and fits can have unrelated denominators
// where the actual predictions are simple fractions. Reduce each value
// at its own knot first. Select the common grid in order of increasing
// denominator width, not in axis order: reversing the spectrum must not change
// which predictions survive a distant, ill-scaled window. Never attach
// a higher-degree fit across knots: resampling stays piecewise linear.
fn Spectrum::retain_predictions(
  self : Spectrum,
  points : Array[GridPolynomial?],
) -> Spectrum {
  let mut unit = grid_exponent(self.values)
  for point in points {
    if point is Some(p) && p.y_exp < unit {
      unit = p.y_exp
    }
  }
  let n = self.length()
  let values = Array::make(n, 0N)
  let denominators = Array::make(n, 1N)
  for i in 0..<n {
    guard points[i] is Some(p) else {
      values[i] = grid_integer(self.values[i], unit)
      continue
    }
    let t = grid_integer(self.axis[i], p.x_exp)
    let v = evaluate_grid(p.coefficients, t) << (p.y_exp - unit)
    let g = grid_gcd(v.abs(), p.denominator)
    values[i] = v / g
    denominators[i] = p.denominator / g
  }
  // A shifted window evaluates one polynomial at several knots. Some
  // numerators cancel more factors than others. Admit the reduced group
  // as a whole, otherwise a mix of exact and coefficient-rounded points
  // is no longer a polynomial. A common denominator within a single fit
  // divides the original fit denominator. Lines are reserved separately.
  let mut lo = 0
  while lo < n {
    guard points[lo] is Some(p) && p.coefficients.length() > 2 else {
      lo += 1
      continue
    }
    let mut hi = lo + 1
    let mut d = denominators[lo]
    while hi < n &&
          points[hi] is Some(q) &&
          q.denominator == p.denominator &&
          same_projection(p, q) {
      let b = denominators[hi]
      if d != b {
        d = d / grid_gcd(d, b) * b
      }
      hi += 1
    }
    for i in lo..<hi {
      if denominators[i] != d {
        values[i] = values[i] * (d / denominators[i])
        denominators[i] = d
      }
    }
    lo = hi
  }
  self.retain_fractions(values, denominators, unit, predictions=points)
}

///|
// Find straight runs from the unrounded ordinates themselves. This also
// works for averages of independently aligned spectra and overlapping
// fits, where there is no single source segment to inherit. Compare
// adjacent slopes by cancelling their shared middle denominator.
fn Spectrum::retain_fractions(
  self : Spectrum,
  values : Array[BigInt],
  denominators : Array[BigInt],
  unit : Int32,
  predictions? : Array[GridPolynomial?],
) -> Spectrum {
  let n = self.length()
  let xe = grid_exponent(self.axis)
  let runs : Array[(Int32, Int32)] = []
  let mut left = 0
  let mut previous = 0N
  let mut width = 0N
  let mut x = grid_integer(self.axis[0], xe)
  for i in 1..<n {
    let t = grid_integer(self.axis[i], xe)
    let dx = t - x
    let dy = values[i] * denominators[i - 1] - values[i - 1] * denominators[i]
    if i > 1 &&
      (
        denominators[i - 2].is_zero() ||
        denominators[i - 1].is_zero() ||
        denominators[i].is_zero() ||
        previous * dx * denominators[i] != dy * width * denominators[i - 2]
      ) {
      if i - 1 > left + 1 {
        runs.push((left, i - 1))
      }
      left = i - 1
    }
    previous = dy
    width = dx
    x = t
  }
  if n - 1 > left + 1 {
    runs.push((left, n - 1))
  }
  // Reserve complete straight runs before admitting unrelated knots.
  let mut divisor = 1N
  for run in runs {
    let (lo, hi) = run
    for i in lo..<=hi {
      guard common_divisor(divisor, denominators[i]) is Some(next) else {
        return self.compact_runs(unit, values, denominators, runs)
      }
      divisor = next
    }
  }
  self.use_fractions(values, denominators, unit, divisor, predictions?)
}

///|
// Each interpolation segment can have a different denominator. Retain
// the exact values on a common grid when its size is bounded. For a very
// irregular mesh the LCM can grow without limit; in that case reduce
// the actual ordinates before choosing a bounded shared denominator.
fn Spectrum::retain_grid(
  self : Spectrum,
  points : Array[GridPolynomial?],
) -> Spectrum {
  let mut unit = grid_exponent(self.values)
  let mut divisor = 1N
  for point in points {
    if point is Some(p) {
      if p.y_exp < unit {
        unit = p.y_exp
      }
      guard common_divisor(divisor, p.denominator) is Some(next) else {
        return self.retain_predictions(points)
      }
      divisor = next
    }
  }
  let values = Array::makei(self.length(), fn(i) {
    match points[i] {
      Some(p) => {
        let t = grid_integer(self.axis[i], p.x_exp)
        let y = evaluate_grid(p.coefficients, t)
        (y << (p.y_exp - unit)) * (divisor / p.denominator)
      }
      None => grid_integer(self.values[i], unit) * divisor
    }
  })
  { ..self, precise: Some({ values, exponent: unit, divisor, }), lines: [], }
}
