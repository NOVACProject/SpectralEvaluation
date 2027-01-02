#pragma once

#include <vector>
#include <SpectralEvaluation/Evaluation/ReferenceFitResult.h>

namespace novac
{

class CSpectrumInfo;
struct DoasResult;
struct SpectrometerModel;

#define MARK_BAD_EVALUATION 0x0001
#define MARK_DELETED 0x0002

/// CEvaluationResult is a storage container for the results after evaluating one single spectrum.
/// It contains an array of CReferenceFitResult:s - one for each
/// reference spectrum that was included in the fit, and other information about the fit -
/// such as Delta, ChiSquare, the number of iterations required and the fitted polynomial.
class CEvaluationResult
{
public:
    CEvaluationResult();

    CEvaluationResult(const CEvaluationResult& b);
    CEvaluationResult& operator=(const CEvaluationResult& b);

    /// Converts a DoasResult into a CEvaluationResult, these two classes are just two different ways of storing the
    /// result of a DOAS fit.
    CEvaluationResult(const DoasResult& b);

    /// The evaluated result for the reference files
    std::vector<CReferenceFitResult> m_referenceResult;

    /// The result for the polynomial.
    /// The polynomial is stored so that m_polynomial[i] is the i:th order term
    double m_polynomial[6];

    /// The delta of the fit (peak-to-peak value of the residual)
    double m_delta = 0.0;

    /// The Chi-square of the fit
    double m_chiSquare = 0.0;

    /// The number of steps required to make the fitting
    long m_stepNum = 0;

    /// The status of the evaluation.
    /// if (m_evaluationStatus & MARK_BAD_EVALUATION) then the spectrum is marked as a bad evaluation
    /// if (m_evaluationStatus & MARK_DELETED) then the spectrum is marked as deleted (used in post-flux calculations)
    int m_evaluationStatus = 0;

    // ---- Public methods ----

    size_t NumberOfSpecies() const { return m_referenceResult.size(); }

    /// Increases the list of references evaluated by inserting a
    /// new CReferenceFitResult into m_referenceResult and giving it the provided name.
    /// @return The new number of references.
    size_t InsertSpecie(const std::string& name);

    /// Checks the goodness of fit for this spectrum.
    /// The saturation level is the fit intensity divided by the maximum possible intensity of the spectrum,
    /// which is the maximum of a single readout if info.m_average is set and otherwise this times the number of
    /// readouts (see SpectrometerModel::NumberOfReadouts for spectra where this is missing).
    /// A fit intensity of at most one is assumed to already be a saturation level.
    /// @param info The information about this spectrum
    /// @param spectrometerModel (optional) the model of the spectrometer which collected the spectrum.
    ///     If this is null then the model is retrieved from the database using the model name in the info.
    /// @param chi2Limit (optional) the limit of chi2 to use
    /// @param upperLimit (optional) the upper limit to use on the saturation level
    /// @param lowerLimit (optional) the lower limit to use on the saturation level
    /// @return true if this spectrum result is marked as bad (see IsBad), otherwise returns false.
    bool CheckGoodnessOfFit(const CSpectrumInfo& info, const SpectrometerModel* spectrometerModel = nullptr, float chi2Limit = -1, float upperLimit = -1, float lowerLimit = -1);

    /// Returns true if this spectrum is judged as being an ok spectrum
    bool IsOK() const { return !(m_evaluationStatus & MARK_BAD_EVALUATION); }

    /// Returns true if this spectrum is judged as being a bad spectrum
    bool IsBad() const { return (m_evaluationStatus & MARK_BAD_EVALUATION); }

    /// Returns true if this spectrum is marked as deleted
    bool IsDeleted() const { return (m_evaluationStatus & MARK_DELETED); }

    /// Marks the current spectrum with the supplied flag.
    /// @param MARK_FLAG The flag to add, must be MARK_BAD_EVALUATION or MARK_DELETED.
    /// @return true on success (i.e. the flag to add is valid).
    bool MarkAs(int MARK_FLAG);

    /// Removes the supplied flag from the current spectrum.
    /// @param MARK_FLAG The flag to remove, must be MARK_BAD_EVALUATION or MARK_DELETED.
    /// @return true on success (i.e. the flag to remove is valid).
    bool RemoveMark(int MARK_FLAG);

};
}