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
/// Linear interpolation within the measured domain; extrapolation is refused.
pub fn interpolate(input : Spectrum, x : Double) -> Double raise SpectralError {
  finite(x, "interpolation coordinate")
  if x < input.axis[0] || x > input.axis[input.length() - 1] {
    raise Invalid("interpolation would extrapolate")
  }
  let i = lower_segment(input.axis, x)
  segment_value(input, i, x)
}

///|
/// Two-pointer resampling in O(n+m), with owned axis and intensity arrays.
pub fn resample(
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
  let output = Array::make(axis.length(), 0.0)
  let mut segment = 0
  for i in 0..<axis.length() {
    while segment + 2 < input.length() && input.axis[segment + 1] < axis[i] {
      segment = segment + 1
    }
    output[i] = segment_value(input, segment, axis[i])
  }
  spectrum(axis, output)
}

///|
/// Crop to a closed interval, inserting interpolated endpoints when needed.
/// At least three distinct coordinates must remain.
pub fn crop(
  input : Spectrum,
  left : Double,
  right : Double,
) -> Spectrum raise SpectralError {
  finite(left, "crop left")
  finite(right, "crop right")
  if left >= right {
    raise Invalid("crop endpoints must increase")
  }
  let axis = [left]
  let values = [interpolate(input, left)]
  for i in 0..<input.length() {
    if input.axis[i] > left && input.axis[i] < right {
      axis.push(input.axis[i])
      values.push(input.values[i])
    }
  }
  axis.push(right)
  values.push(interpolate(input, right))
  spectrum(axis, values)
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
