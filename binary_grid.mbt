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
