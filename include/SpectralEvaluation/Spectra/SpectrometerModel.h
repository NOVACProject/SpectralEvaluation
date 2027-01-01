#pragma once

#include <string>
#include <vector>

namespace novac
{

class CSpectrumInfo;

/// Describes the properties of one type of spectrometer.
///
/// The maximum possible intensity of a spectrum depends on the range of the ADC (maximumIntensityForSingleReadout)
/// and on how the readouts are combined into one spectrum (averagesSpectra):
///   - Averaging spectrometer: the maximum is the range of the ADC, regardless of the number of readouts.
///   - Co-adding spectrometer: the maximum is the range of the ADC times the number of readouts.
/// Use FullDynamicRangeForSpectrum to get the maximum for a particular spectrum.
///
/// The spectrum files (.pak and .std) don't contain the range of the ADC nor if the spectrum is an average.
/// A program which knows which spectrometer was used should hence pass that model on, e.g. using
/// CScanFileHandler::SetSpectrometerModel. If the model isn't known then use ResolveSpectrometerModel.
struct SpectrometerModel
{
    struct PixelRange
    {
        PixelRange();
        PixelRange(int low, int high);

        int from;
        int to;
    };

    SpectrometerModel()
        : modelName("S2000"), maximumIntensityForSingleReadout(4095), numberOfChannels(1)
    {
    }

    /// Creates a not-custom spectrometer model (for internal use)
    SpectrometerModel(const std::string& name, double maxIntensity, int pixelsOnDetector = 2048, bool averages = false)
        :modelName(name), maximumIntensityForSingleReadout(maxIntensity), numberOfPixels(pixelsOnDetector), numberOfChannels(1), isCustom(false), averagesSpectra(averages)
    {
    }

    SpectrometerModel(const std::string& name, double maxIntensity, bool custom = true, bool averages = false)
        :modelName(name), maximumIntensityForSingleReadout(maxIntensity), numberOfChannels(1), isCustom(custom), averagesSpectra(averages)
    {
    }

    /// The given name for this spectrometer model. Name comparisons are not case sensitive.
    std::string modelName = "S2000";

    /// The maximum intensity of a single readout of this device, defines the dynamic range of the ADC.
    /// NB: To get the maximum intensity of a particular spectrum call FullDynamicRangeForSpectrum
    double maximumIntensityForSingleReadout = 4095;

    /// The number of pixels on the detector.
    int numberOfPixels = 2048;

    /// The number of optically covered pixels, used to determine an electronic offset.
    PixelRange coveredPixels = PixelRange(20, 200);

    /// The (maximum) number of channels.
    int numberOfChannels = 1;

    /// Set to true for user defined models, used to separate built-in models from user defined ones.
    bool isCustom = true;

    /// Returns true if this model is not well defined.
    bool IsUnknown() const { return modelName.size() == 0 || modelName == "UNKNOWN"; }

    /// For models where averagesSpectra is true, the maximum intensity of any spectrum equals the
    /// maximumIntensityForSingleReadout.
    /// For models where averagesSpectra is false, the maximum intensity of any spectrum equals
    /// maximumIntensityForSingleReadout * number of readouts
    bool averagesSpectra = false;

    /// Calculates the maximum possible intensity of the given spectrum,
    /// based on the number of readouts in the spectrum and this spectrometer model.
    /// If the spectrum doesn't contain the number of readouts, then this is estimated, see NumberOfReadouts.
    /// @param info The information on the spectrum.
    /// @return The maximum possible intensity.
    double FullDynamicRangeForSpectrum(const CSpectrumInfo& info) const;

    /// Retrieves the number of readouts in the given spectrum.
    /// Some spectra have the number of readouts (m_numSpec) wrongly set to zero. The number is then estimated as the
    /// smallest number of co-added readouts which can give the peak intensity (m_peakIntensity) of the spectrum.
    /// The estimate is only meaningful for spectra where the readouts are co-added.
    /// @param info The information on the spectrum.
    /// @return The number of readouts, always at least one.
    int NumberOfReadouts(const CSpectrumInfo& info) const;
};

class CSpectrometerDatabase
{
public:
    static CSpectrometerDatabase& GetInstance()
    {
        static CSpectrometerDatabase singletonInstance;
        return singletonInstance;
    }

    /// Retrieves a spectrometer model by name.
    /// @param modelName The name of the model, the comparison is not case sensitive.
    /// @return The properties of the spectrometer. If the model cannot be found, then an 'unknown spectrometer' is
    ///     returned. This has the range of a 12-bit device (4095), use TryGetModel to detect that the model is missing.
    SpectrometerModel GetModel(const std::string& modelName);

    /// Retrieves a spectrometer model by name and tells if the model exists in this database.
    /// @param modelName The name of the model, the comparison is not case sensitive.
    /// @param spectrometerModel Will be set to the properties of the model if it is found, otherwise this is not
    ///     changed.
    /// @return true if the model was found.
    bool TryGetModel(const std::string& modelName, SpectrometerModel& spectrometerModel) const;

    /// Retrieves a spectrometer model by index.
    /// @param modelIndex The zero-based index into the list returned by 'ListModels()'.
    /// @return The properties of the spectrometer. If the model cannot be found, then an 'unknown spectrometer' is
    ///     returned.
    SpectrometerModel GetModel(int modelIndex);

    /// Attempts to guess the spectrometer model from a provided serialnumber.
    static SpectrometerModel GuessModelFromSerial(const std::string& deviceSerialNumber);

    /// Finds the index of a spectrometer model in the list returned by 'ListModels()'.
    /// @param modelName The name of the model, the comparison is not case sensitive.
    /// @return The index, or -1 if the model cannot be found.
    int GetModelIndex(const std::string& modelName);

    /// Lists the names of all configured spectrometer models.
    std::vector<std::string> ListModels() const;

    /// Checks if a spectrometer model exists in this database.
    /// @param modelName The name of the model, the comparison is not case sensitive.
    /// @return true if a model with the given name exists.
    bool Exists(const std::string& modelName) const;

    /// Adds a new model to this database.
    /// @param newModel The model to add.
    /// @return true if successful, false if there already is a model with the same name.
    bool AddModel(const SpectrometerModel& newModel);

    static SpectrometerModel SpectrometerModel_Unknown() { return SpectrometerModel{ "UNKNOWN", 4095, false, false }; }
    static SpectrometerModel SpectrometerModel_S2000() { return SpectrometerModel{ "S2000", 4095, false, false }; }
    static SpectrometerModel SpectrometerModel_USB2000() { return SpectrometerModel{ "USB2000", 4095, false, false }; }
    static SpectrometerModel SpectrometerModel_USB2000Plus() { return SpectrometerModel{ "USB2000+", 65535, false, false }; }
    static SpectrometerModel SpectrometerModel_USB4000() { return SpectrometerModel{ "USB4000", 65535, false, false }; }
    static SpectrometerModel SpectrometerModel_HR2000() { return SpectrometerModel{ "HR2000", 4095, false, false }; }
    static SpectrometerModel SpectrometerModel_HR4000() { return SpectrometerModel{ "HR4000", 16535, false, false }; }
    static SpectrometerModel SpectrometerModel_QE65000() { return SpectrometerModel{ "QE65000", 65535, 1024, false }; }
    static SpectrometerModel SpectrometerModel_MAYAPRO() { return SpectrometerModel{ "MAYAPRO", 65535, false, false }; }
    static SpectrometerModel SpectrometerModel_AVASPEC() { return SpectrometerModel{ "AVASPEC", 16383, false, false }; }
    static SpectrometerModel SpectrometerModel_FLAME() { return SpectrometerModel{ "FLAME", 65536, false, true }; }

private:
    CSpectrometerDatabase();

    std::vector<SpectrometerModel> modelDb;
    const SpectrometerModel unknown = SpectrometerModel{ "", 4095, false, false };
};

// ---- Free functions, useful for spectrometer related questions ----

/// Calculates the maximum intensity necessary to display a spectrum with the
/// provided collection properties, based on the number of spectra measured and
/// the spectrometer model.
/// NB: The model is guessed from the serial number only, the model name in the info is ignored.
/// If the model is known, then use SpectrometerModel::FullDynamicRangeForSpectrum instead.
/// @param info The information on the spectrum.
/// @return The maximum possible intensity.
double FullDynamicRangeForSpectrum(const CSpectrumInfo& info);

/// Finds the best available spectrometer model for a spectrum, using only the information in the spectrum itself.
/// 1. The model name of the spectrum is used if it exists in the CSpectrometerDatabase. The exception is "S2000",
///    which is the default value in CSpectrumInfo and hence doesn't tell if the model name has been set.
/// 2. Otherwise the model is guessed from the serial number of the device.
/// 3. If the serial number isn't recognized either, then the 'unknown spectrometer' is returned,
///    check this using SpectrometerModel::IsUnknown.
/// The returned model averages spectra if the found model does so or if the spectrum is marked as being an average.
/// @param info The information on the spectrum.
/// @return The properties of the spectrometer.
SpectrometerModel ResolveSpectrometerModel(const CSpectrumInfo& info);

}
