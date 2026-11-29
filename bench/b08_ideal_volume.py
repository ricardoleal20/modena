"""Independent ideal rigid-gas volume law for the B08 acceptance check."""

import math


def _log_poisson_prefixes(x, order):
    """Return logs of the unnormalized Poisson prefixes through `order`."""
    total = term = 0.0
    yield total
    if x == 0.0:
        yield from (0.0 for _ in range(order))
        return
    log_x = math.log(x)
    for count in range(1, order + 1):
        term += log_x - math.log(count)
        high, low = max(total, term), min(total, term)
        total = high + math.log1p(math.exp(low - high))
        yield total


def ideal_volume_reference(molecules, beta_pressure, minimum_volume, probes):
    """Return conditional Gamma moments and CDF values at `probes`.

    The density in volume is proportional to V**molecules * exp(-beta_P*V).
    Conditioning on volume above the cutoff is equivalent to conditioning a
    Poisson process on fewer than shape=molecules+1 arrivals at the cutoff.
    The excess volume is then a mixture of the remaining Erlang waiting times.
    This keeps both normalization and variance stable deep in the tail.
    """
    if type(molecules) is not int or molecules < 1:
        raise ValueError("molecules must be a positive integer")
    if not (math.isfinite(beta_pressure) and beta_pressure > 0.0):
        raise ValueError("beta_pressure must be finite and positive")
    if not (math.isfinite(minimum_volume) and minimum_volume >= 0.0):
        raise ValueError("minimum_volume must be finite and nonnegative")
    x_min = beta_pressure * minimum_volume
    if not math.isfinite(x_min):
        raise ValueError("scaled minimum volume is out of range")

    if x_min == 0.0:
        weights = [1.0] + [0.0] * molecules
    else:
        log_x = math.log(x_min)
        logs = [count * log_x - math.lgamma(count + 1) for count in range(molecules + 1)]
        largest = max(logs)
        weights = [math.exp(log_weight - largest) for log_weight in logs]
        mass = math.fsum(weights)
        weights = [weight / mass for weight in weights]

    shapes = range(molecules + 1, 0, -1)
    mean_shape = math.fsum(weight * shape for weight, shape in zip(weights, shapes))
    between = math.fsum(
        weight * (shape - mean_shape) ** 2 for weight, shape in zip(weights, shapes)
    )
    mean = minimum_volume + mean_shape / beta_pressure
    variance = ((mean_shape + between) / beta_pressure) / beta_pressure
    if not math.isfinite(mean) or not math.isfinite(variance):
        raise ValueError("ideal volume moments are out of range")

    cdf = []
    for volume in probes:
        if not math.isfinite(volume):
            raise ValueError("CDF probes must be finite")
        if volume <= minimum_volume:
            cdf.append(0.0)
            continue
        x = beta_pressure * (volume - minimum_volume)
        if math.isinf(x):
            cdf.append(1.0)
            continue
        log_prefixes = list(_log_poisson_prefixes(x, molecules))
        probability = math.fsum(
            -weight * math.expm1(min(0.0, prefix - x))
            for weight, prefix in zip(weights, reversed(log_prefixes))
        )
        cdf.append(min(1.0, probability))
    return {"mean": mean, "variance": variance, "cdf": cdf}
