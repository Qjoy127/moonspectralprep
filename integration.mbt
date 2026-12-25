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
fn positive_segment(
  x0 : Double,
  x1 : Double,
  y0 : Double,
  y1 : Double,
) -> (Double, Double) {
  let width = x1 - x0
  if y0 <= 0.0 && y1 <= 0.0 {
    (0.0, x0)
  } else if y0 < 0.0 {
    let span = width * (y1 / (y1 - y0))
    (span * y1 / 2.0, x1 - span / 3.0)
  } else if y1 < 0.0 {
    let span = width * (y0 / (y0 - y1))
    (span * y0 / 2.0, x0 + span / 3.0)
  } else {
    let fraction = (y0 + 2.0 * y1) / (3.0 * (y0 + y1))
    (width * (y0 + y1) / 2.0, x0 + width * fraction)
  }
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
  let left_value = interpolate(input, left)
  let right_value = interpolate(input, right)
  let axis = [left]
  let values = [left_value]
  for i in 0..<input.length() {
    if input.axis[i] > left && input.axis[i] < right {
      axis.push(input.axis[i])
      values.push(input.values[i])
    }
  }
  axis.push(right)
  values.push(right_value)
  if remove_chord {
    for i in 0..<axis.length() {
      let before = axis[i] - left
      let after = right - axis[i]
      // Subtract the common offset before the interpolated difference.
      values[i] = if before <= after {
        values[i] -
        left_value -
        segment_delta(right_value - left_value, before, right - left)
      } else {
        values[i] -
        right_value -
        segment_delta(left_value - right_value, after, right - left)
      }
    }
  }
  let pieces : Array[Double] = []
  let mut positive_area = 0.0
  let mut centroid = 0.0
  let mut height = values[0]
  let mut height_position = left
  for i in 0..<axis.length() {
    if values[i] > height {
      height = values[i]
      height_position = axis[i]
    }
    if i == 0 {
      continue
    }
    let x0 = axis[i - 1]
    let x1 = axis[i]
    let y0 = values[i - 1]
    let y1 = values[i]
    let piece = (x1 - x0) * (y0 + y1) / 2.0
    pieces.push(piece)
    let (positive, position) = positive_segment(x0, x1, y0, y1)
    if positive > 0.0 {
      positive_area = positive_area + positive
      centroid = centroid + (position - centroid) * (positive / positive_area)
    }
  }
  let area = compensated_sum(pieces)
  ignore(checked_result(positive_area, "positive band area"))
  let positive_centroid = if positive_area > 0.0 {
    Some(checked_result(centroid, "band centroid"))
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
