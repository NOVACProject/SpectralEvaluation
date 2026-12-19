#pragma once

// Mathematical, physical and unit-conversion constants shared by all NOVAC programs.
// Each constant is defined here once, at full double precision. Don't add copies elsewhere.

namespace novac
{

// ---------------------------------- Mathematical constants ----------------------------------

/// The ratio of a circle's circumference to its diameter.
constexpr double MATH_PI = 3.14159265358979323846;

/// Two times PI, a full circle in radians.
constexpr double MATH_TWO_PI = 2.0 * MATH_PI;

/// PI divided by two, a right angle in radians.
constexpr double MATH_HALF_PI = 0.5 * MATH_PI;

// ---------------------------------- Angle conversions ----------------------------------

/// Multiply an angle in degrees by this to get the angle in radians.
constexpr double DEGREES_TO_RADIANS = MATH_PI / 180.0;

/// Multiply an angle in radians by this to get the angle in degrees.
constexpr double RADIANS_TO_DEGREES = 180.0 / MATH_PI;

// ---------------------------------- Physical constants (SI 2019, exact) ----------------------------------

/// The Avogadro constant, in molecules per mole.
constexpr double AVOGADRO_CONSTANT = 6.02214076e23;

/// The Boltzmann constant, in J/K.
constexpr double BOLTZMANN_CONSTANT = 1.380649e-23;

/// The Planck constant, in J s.
constexpr double PLANCK_CONSTANT = 6.62607015e-34;

/// The speed of light in vacuum, in m/s.
constexpr double SPEED_OF_LIGHT = 299792458.0;

// ---------------------------------- Earth ----------------------------------

/// The radius of the Earth used for distances between GPS positions, in meters.
constexpr double EARTH_RADIUS_METERS = 6367000.0;

// ---------------------------------- Column units ----------------------------------

/// The number of molecules / cm2 in one ppmm. This is the NOVAC convention for converting
/// between columns (and cross sections) in molecules / cm2 and in ppmm.
constexpr double MOLECULES_PER_CM2_PER_PPMM = 2.5e15;

}  // namespace novac
