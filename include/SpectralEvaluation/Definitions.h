#pragma once

#include <SpectralEvaluation/Constants.h>

/** Not initialized values are set to 'NOT_A_NUMBER' to indicate that a value is missing.
This can e.g. be the case if only the wind-direction (and not the wind speed)
is known by an element in the database (which can be the case if a the
wind direction was calculated by combining two scans). */
#define NOT_A_NUMBER -9999.0

// The maximum number of references to include in any Doas fit.
// TODO: Remove, this is only used for fixed size arrays, which we should try to avoid.
#define MAX_N_REFERENCES 10

// Deprecated: use novac::DEGREES_TO_RADIANS and novac::RADIANS_TO_DEGREES from Constants.h.
// These remain only until the programs have moved to the constants, then they will be removed.
#define DEGREETORAD (novac::DEGREES_TO_RADIANS)
#define RADTODEGREE (novac::RADIANS_TO_DEGREES)
