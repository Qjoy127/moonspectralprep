///|
fn step_json(step : Step) -> Json {
  let args : Array[Json] = [Json::string(step_name(step))]
  match step {
    Asls(asymmetry, options) => {
      args.push(Json::number(asymmetry))
      append_options(args, options)
    }
    Arpls(options) => append_options(args, options)
    Snip(window, decreasing, transformed) => {
      args.push(@json.to_json(window))
      args.push(Json::boolean(decreasing))
      args.push(Json::boolean(transformed))
    }
    PolynomialBaseline(mask, degree) => {
      args.push(@json.to_json(mask))
      args.push(@json.to_json(degree))
    }
    LocalPolynomial(window, degree, order) => {
      args.push(@json.to_json(window))
      args.push(@json.to_json(degree))
      args.push(@json.to_json(order))
    }
    Median(window) => args.push(@json.to_json(window))
    Scatter(model) => args.push(model.to_json())
    Affine(first, second) | Crop(first, second) => {
      args.push(Json::number(first))
      args.push(Json::number(second))
    }
    Resample(axis) => args.push(@json.to_json(axis))
    Absorbance(percent) | Transmittance(percent) =>
      args.push(Json::boolean(percent))
    Snv | UnitVector | RangeNormalize => ()
  }
  Json::array(args)
}

///|
fn append_options(args : Array[Json], options : IterationOptions) -> Unit {
  args.push(Json::number(options.lambda))
  args.push(@json.to_json(options.max_iterations))
  args.push(Json::number(options.tolerance))
}

///|
pub fn Pipeline::to_json(self : Pipeline) -> Json {
  Json::object({
    "schema": Json::number(1.0),
    "maximum_work": Json::number(self.maximum_work),
    "require_convergence": Json::boolean(self.require_convergence),
    "steps": Json::array(self.steps.map(step_json)),
  })
}

///|
fn config_number(value : Json) -> Double raise SpectralError {
  guard value is Json::Number(number, ..) else {
    raise Invalid("numeric parameter required")
  }
  finite(number, "pipeline parameter")
  number
}

///|
fn config_integer(value : Json) -> Int32 raise SpectralError {
  let number = config_number(value)
  if number < 0.0 || number > 2048.0 || number.to_int().to_double() != number {
    raise Invalid("expected a bounded integer parameter")
  }
  number.to_int()
}

///|
fn config_flag(value : Json) -> Bool raise SpectralError {
  match value {
    Json::True => true
    Json::False => false
    _ => raise Invalid("boolean parameter required")
  }
}

///|
fn config_vector(value : Json) -> Array[Json] raise SpectralError {
  guard value is Json::Array(items) else {
    raise Invalid("expected parameter array")
  }
  if items.length() < 3 || items.length() > 65536 {
    raise Budget("parameter array needs 3..65536 entries")
  }
  items
}

///|
fn config_options(
  lambda : Json,
  iterations : Json,
  tolerance : Json,
) -> IterationOptions raise SpectralError {
  iteration_options(
    lambda=config_number(lambda),
    max_iterations=config_integer(iterations),
    tolerance=config_number(tolerance),
  )
}

///|
fn config_step(value : Json) -> Step raise SpectralError {
  guard value is Json::Array(args) else { raise Invalid("expected step array") }
  match args {
    [Json::String("asls"), asymmetry, lambda, iterations, tolerance] =>
      Asls(
        config_number(asymmetry),
        config_options(lambda, iterations, tolerance),
      )
    [Json::String("arpls"), lambda, iterations, tolerance] =>
      Arpls(config_options(lambda, iterations, tolerance))
    [Json::String("snip"), window, decreasing, transformed] =>
      Snip(
        config_integer(window),
        config_flag(decreasing),
        config_flag(transformed),
      )
    [Json::String("polynomial_baseline"), mask, degree] =>
      PolynomialBaseline(
        config_vector(mask).map(config_flag),
        config_integer(degree),
      )
    [Json::String("local_polynomial"), window, degree, order] =>
      LocalPolynomial(
        config_integer(window),
        config_integer(degree),
        config_integer(order),
      )
    [Json::String("median"), window] => Median(config_integer(window))
    [Json::String("snv")] => Snv
    [Json::String("unit_vector")] => UnitVector
    [Json::String("range_normalize")] => RangeNormalize
    [Json::String("msc"), model] => Scatter(scatter_model_from_json(model))
    [Json::String("affine"), scale, offset] =>
      Affine(config_number(scale), config_number(offset))
    [Json::String("crop"), left, right] =>
      Crop(config_number(left), config_number(right))
    [Json::String("resample"), axis] =>
      Resample(config_vector(axis).map(config_number))
    [Json::String("absorbance"), percent] => Absorbance(config_flag(percent))
    [Json::String("transmittance"), percent] =>
      Transmittance(config_flag(percent))
    _ => raise Invalid("unknown pipeline step or incorrect argument count")
  }
}

///|
pub fn pipeline_from_json(value : Json) -> Pipeline raise SpectralError {
  let fields = require_keys(value, [
    "schema", "steps", "maximum_work", "require_convergence",
  ])
  guard required_field(fields, "steps") is Json::Array(steps) else {
    raise Invalid("expected steps array")
  }
  if steps.length() < 1 || steps.length() > 32 {
    raise Budget("pipeline needs 1..32 steps")
  }
  pipeline(
    steps.map(config_step),
    maximum_work=config_number(required_field(fields, "maximum_work")),
    require_convergence=config_flag(
      required_field(fields, "require_convergence"),
    ),
  )
}
