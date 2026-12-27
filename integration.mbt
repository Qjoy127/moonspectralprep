///|
pub(all) struct BandMetrics {
  area : Double
  positive_area : Double
  positive_centroid : Double?
  height : Double
  height_position : Double
  sampled_points : Int32
}

///|
// Accumulate twice the positive area and six times its first moment.
// Common binary grid units cancel in the centroid, even for tiny signals.
priv struct PositiveMoments {
  mut weight : BigInt
  mut moment : BigInt
  mut shift : Int32
}

///|
fn PositiveMoments::add(
  self : PositiveMoments,
  x0 : BigInt,
  y0 : BigInt,
  x1 : BigInt,
  y1 : BigInt,
) -> Unit {
  if y0 <= 0N && y1 <= 0N {
    return
  }
  let dx = x1 - x0
  if y0 >= 0N && y1 >= 0N {
    let scaled = dx << self.shift
    self.weight = self.weight + scaled * (y0 + y1)
    self.moment = self.moment +
      scaled * ((2N * x0 + x1) * y0 + (x0 + 2N * x1) * y1)
    return
  }
  // The positive triangle reaches a fraction yp / den of the segment.
  // Keep guard bits for both divisions, rather than multiplying unrelated
  // crossing denominators together over the entire spectrum.
  let (xp, yp, other, direction) = if y0 > 0N {
    (x0, y0, y1, dx)
  } else {
    (x1, y1, y0, -dx)
  }
  let den = yp - other
  let bits = 80 + 2 * den.bit_length()
  if bits > self.shift {
    let factor = 1N << (bits - self.shift)
    self.weight = self.weight * factor
    self.moment = self.moment * factor
    self.shift = bits
  }
  let w = (dx * yp * yp) << self.shift
  self.weight = self.weight + w / den
  self.moment = self.moment + w * (3N * xp * den + direction * yp) / (den * den)
}

///|
/// Exact integral of the piecewise-linear interpolant, including partial
/// endpoint segments. Optional chord removal is local to this band.
/// Positive centroid uses only signal above zero, independently of signed area.
pub fn integrate_band(
  input : Spectrum,
  left : Double,
  right : Double,
  remove_chord~ : Bool = false,
) -> BandMetrics raise SpectralError {
  finite(left, "band left")
  finite(right, "band right")
  if left >= right {
    raise Invalid("band endpoints must increase")
  }
  if left < input.axis[0] || right > input.axis[input.length() - 1] {
    raise Invalid("integration would extrapolate")
  }
  let lo = lower_segment(input.axis, left)
  let k = lower_segment(input.axis, right)
  let hi = if input.axis[k] == right { k } else { k + 1 }
  // Interpolated endpoints have at most two different denominators. A
  // common grid makes widths, interpolation, optional chord removal and
  // signed trapezoids exact up to one final rounding of the band integral.
  let axis = [left]
  let measured = [input.values[lo]]
  for i in (lo + 1)..<hi {
    axis.push(input.axis[i])
    measured.push(input.values[i])
  }
  axis.push(right)
  measured.push(input.values[hi])
  let xe = grid_exponent([..axis, input.axis[lo], input.axis[hi]])
  // Use unrounded ordinates only at the knots. Even for a curved fit,
  // partial segments remain linear; never integrate the fitted curve.
  let model = input.projected_band(lo, hi)
  let (ye, divisor) = match model {
    Some(p) => (p.y_exp, p.denominator)
    None =>
      match input.precise {
        Some(g) => (g.exponent, g.divisor)
        None => (grid_exponent(measured), 1N)
      }
  }
  let x = fn(i : Int32) { grid_integer(input.axis[i], xe) }
  let y = fn(i : Int32) {
    match model {
      Some(p) =>
        evaluate_grid(p.coefficients, grid_integer(input.axis[i], p.x_exp))
      None =>
        match input.precise {
          Some(g) => g.values[i]
          None => grid_integer(input.values[i], ye)
        }
    }
  }
  let a = grid_integer(left, xe)
  let b = grid_integer(right, xe)
  let endpoint = fn(i : Int32, t : BigInt) {
    if t == x(i) {
      (y(i), 1N)
    } else if t == x(i + 1) {
      (y(i + 1), 1N)
    } else {
      ((x(i + 1) - t) * y(i) + (t - x(i)) * y(i + 1), x(i + 1) - x(i))
    }
  }
  let (ln, ld) = endpoint(lo, a)
  let (rn, rd) = endpoint(hi - 1, b)
  let l = ln * rd
  let r = rn * ld
  let common = ld * rd
  let denom = divisor * (if remove_chord { common * (b - a) } else { common })
  let positive : PositiveMoments = { weight: 0N, moment: 0N, shift: 0, }
  let mut previous_x = a
  let mut previous_y = if remove_chord { 0N } else { l }
  let mut peak = previous_y
  let mut height_position = left
  let mut integral = 0N
  for i in 1..<axis.length() {
    let last = i == axis.length() - 1
    let xi = if last { b } else { x(lo + i) }
    let raw = if last { r } else { y(lo + i) * common }
    let yi = if remove_chord {
      (raw - l) * (b - a) - (r - l) * (xi - a)
    } else {
      raw
    }
    integral = integral + (xi - previous_x) * (previous_y + yi)
    positive.add(previous_x, previous_y, xi, yi)
    if yi > peak {
      peak = yi
      height_position = axis[i]
    }
    previous_x = xi
    previous_y = yi
  }
  let area = grid_value(integral, denom, xe + ye - 1)
  let height = grid_value(peak, denom, ye)
  let positive_area = grid_value(
    positive.weight,
    denom,
    xe + ye - 1 - positive.shift,
  )
  let positive_centroid = if positive_area > 0.0 {
    Some(grid_value(positive.moment, 3N * positive.weight, xe))
  } else {
    None
  }
  {
    area,
    positive_area,
    positive_centroid,
    height,
    height_position,
    sampled_points: axis.length(),
  }
}

///|
/// Divide signed areas; reject a small denominator using a caller threshold.
pub fn band_ratio(
  numerator : BandMetrics,
  denominator : BandMetrics,
  minimum_area~ : Double = 1.0e-12,
) -> Double raise SpectralError {
  finite(minimum_area, "minimum denominator area")
  finite(numerator.area, "numerator area")
  finite(denominator.area, "denominator area")
  if minimum_area <= 0.0 || denominator.area.abs() < minimum_area {
    raise Numerical("band ratio denominator is too small")
  }
  checked_result(numerator.area / denominator.area, "band ratio")
}
