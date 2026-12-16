"""
    PolynomialFit

Struct that stores the values needed for a polynomial fit.

# Fields

- `c`: Vector that holds the coefficients.
- `x0`: Smallest energy with precipitating samples in the data.
- `x1`: Largest energy with precipitating sample in the data.
"""
struct PolynomialFit
    c::Vector{Float64}
    x0::Float64
    x1::Float64
end


"""
    (fit::PolynomialFit)(x)

Function that makes the struct callable, acting as the `function` of the constructed fit.

# Arguments

- `x`: Where the function is evaluated.

# Returns

- The result of the evaluation, given the constructed polynomial fit in the structure.
"""
function (fit::PolynomialFit)(x)
    # Map x from [x0, x1] to [-1, 1]
    scaled_x = (2 * (x - fit.x0) / (fit.x1 - fit.x0)) - 1

    # Adds up the terms (number of terms is degree + 1) and return
    result = 0.0
    for k in 0:length(fit.c) - 1
        result += fit.c[k + 1] * scaled_x^k
    end
    return result
end


"""
    polynomial_fit(x, y, degree)

Makes curves of some degree for `x` and `y(x)` using the method of least squares.

# Arguments

- `x`: The value that is a function of `y`, here the energy of the particles.
- `y`: The sampled value, here either onset-time `t0` or east-west-drift `dx`.
- `degree`: Decides to which degree the fitted polynomial should be.

# Returns

- A struct `PolynomialFit` containing necessary information to make the fitted curves.
"""
function polynomial_fit(x, y, degree)
    # Filter to use only values for particles precipitating.
    ok_y = isfinite.(y)
    x_ok = x[ok_y]
    y_ok = y[ok_y]

    # Guard for very small data-sets
    length(x_ok) ≥ degree + 1 || error(
        "Only $(length(x_ok)) valid points, need at least $(degree + 1) for degree $degree"
    )

    # Find the endpoints of the sampled data
    x0, x1 = extrema(x_ok)

    # Matrix with one row per point, one column per power, x scaled to [-1, 1]
    X = zeros(length(x_ok), degree + 1)
    for (i, xi) in enumerate(x_ok)
        scaled_x = (2 * (xi - x0) / (x1 - x0)) - 1
        for k in 0:degree
            X[i, k + 1] = scaled_x^k
        end
    end

    # `\` solves X * c = y in the least-squares sense (X has more rows than columns)
    c = X \ y_ok

    # Return a struct containing the information needed to construct the fit
    return PolynomialFit(c, x0, x1)
end
