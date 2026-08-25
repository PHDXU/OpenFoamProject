"""Reference implementation of the Lu-Yang Eq. (19) scalar model."""

import math


class I0Table:
    def __init__(self, points):
        self.points = tuple((float(x), float(y)) for x, y in points)
        if len(self.points) < 2:
            raise ValueError("I0Table requires at least two points")
        if any(self.points[i][0] >= self.points[i + 1][0] for i in range(len(self.points) - 1)):
            raise ValueError("I0Table coordinates must be strictly increasing")

    def __call__(self, coordinate):
        coordinate = float(coordinate)
        if coordinate < self.points[0][0] or coordinate > self.points[-1][0]:
            raise ValueError("I0Table coordinate is outside the supplied range")
        for (x0, y0), (x1, y1) in zip(self.points, self.points[1:]):
            if coordinate <= x1:
                fraction = (coordinate - x0) / (x1 - x0)
                return y0 + fraction * (y1 - y0)
        return self.points[-1][1]


def turbulent_burning_velocity(
    *,
    sL0,
    u_prime,
    integral_length,
    nu,
    deltaL0,
    lewis_number,
    rho_unburnt,
    rho_burnt,
    pressure,
    i0_table,
    p_ref=101325.0,
):
    values = (sL0, integral_length, nu, deltaL0, lewis_number, rho_unburnt, rho_burnt, pressure, p_ref)
    if any(value <= 0.0 for value in values):
        raise ValueError("all model scales and properties must be positive")
    if u_prime < 0.0 or rho_burnt >= rho_unburnt:
        raise ValueError("u_prime must be non-negative and rho_burnt < rho_unburnt")

    pressure_factor = math.sqrt(pressure / p_ref)
    reynolds = u_prime * integral_length / nu
    if u_prime == 0.0:
        return sL0 * i0_table(0.0)

    stretch_coordinate = 0.25 * (u_prime / sL0) ** 2 * reynolds ** -0.5 * pressure_factor
    i0 = i0_table(stretch_coordinate)
    i0_at_one = i0_table(pressure_factor)
    length_ratio = integral_length / deltaL0
    xi_rate = 0.317 + 0.033 * (sL0 / 1.0) * i0**2
    c = (1.0 - rho_burnt / rho_unburnt) / lewis_number * i0_at_one
    truncation_factor = 1.0 - math.exp(
        -c
        * reynolds**-0.25
        * math.sqrt(length_ratio)
        * 5.5
        * xi_rate
        * u_prime
        / (sL0 * i0)
    )
    area_ratio = math.exp((5.5 * xi_rate + 0.5 * math.log(length_ratio)) * truncation_factor)
    result = sL0 * i0 * area_ratio
    if not math.isfinite(result) or result <= 0.0:
        raise ValueError("Lu-Yang model produced a non-finite burning velocity")
    return result


def xi_from_speeds(turbulent_speed, laminar_speed):
    if turbulent_speed <= 0.0 or laminar_speed <= 0.0:
        raise ValueError("speeds must be positive")
    return max(1.0, turbulent_speed / laminar_speed)

