#include <SpectralEvaluation/Spectra/SpectrometerModel.h>
#include <SpectralEvaluation/StringUtils.h>
#include <SpectralEvaluation/Spectra/SpectrumInfo.h>
#include <algorithm>
#include <cmath>
#include <limits>

namespace novac
{
SpectrometerModel::PixelRange::PixelRange()
    : from(0), to(0)
{
}

SpectrometerModel::PixelRange::PixelRange(int low, int high)
    : from(std::min(low, high)), to(std::max(low, high))
{
}

double SpectrometerModel::FullDynamicRangeForSpectrum(const CSpectrumInfo& info) const
{
    if (averagesSpectra)
    {
        return maximumIntensityForSingleReadout;
    }

    return maximumIntensityForSingleReadout * NumberOfReadouts(info);
}

int SpectrometerModel::NumberOfReadouts(const CSpectrumInfo& info) const
{
    if (info.m_numSpec > 0)
    {
        return static_cast<int>(info.m_numSpec);
    }

    // Margin which makes sure that a saturated spectrum isn't taken for having one more readout than it has,
    // when the actual range of the device is marginally larger than the range of the model (e.g. 4096 vs 4095).
    constexpr double RELATIVE_MARGIN = 0.001;

    const double estimate = std::ceil((1.0 - RELATIVE_MARGIN) * info.m_peakIntensity / maximumIntensityForSingleReadout);

    // The peak intensity isn't finite for .std files without number of readouts.
    if (!std::isfinite(estimate) || estimate < 1.0)
    {
        return 1;
    }

    constexpr double MAX_NUMBER_OF_READOUTS = (std::numeric_limits<int>::max)();
    return static_cast<int>((std::min)(estimate, MAX_NUMBER_OF_READOUTS));
}

CSpectrometerDatabase::CSpectrometerDatabase()
{
    SpectrometerModel s2000 = SpectrometerModel_S2000();
    modelDb.push_back(s2000);

    SpectrometerModel USB2000 = SpectrometerModel_USB2000();
    modelDb.push_back(USB2000);

    SpectrometerModel USB2000Plus = SpectrometerModel_USB2000Plus();
    modelDb.push_back(USB2000Plus);

    SpectrometerModel USB4000 = SpectrometerModel_USB4000();
    modelDb.push_back(USB4000);

    SpectrometerModel HR2000 = SpectrometerModel_HR2000();
    modelDb.push_back(HR2000);

    SpectrometerModel HR4000 = SpectrometerModel_HR4000();
    modelDb.push_back(HR4000);

    SpectrometerModel QE65000 = SpectrometerModel_QE65000();
    modelDb.push_back(QE65000);

    SpectrometerModel MAYAPRO = SpectrometerModel_MAYAPRO();
    modelDb.push_back(MAYAPRO);

    SpectrometerModel AVASPEC = SpectrometerModel_AVASPEC();
    modelDb.push_back(AVASPEC);

    SpectrometerModel FLAME = SpectrometerModel_FLAME();
    modelDb.push_back(FLAME);
}

SpectrometerModel CSpectrometerDatabase::GuessModelFromSerial(const std::string& deviceSerialNumber)
{
    if (Contains(deviceSerialNumber, "D2J"))
    {
        return CSpectrometerDatabase::SpectrometerModel_S2000();
    }
    else if (Contains(deviceSerialNumber, "I2J") || Contains(deviceSerialNumber, "I2P"))
    {
        return CSpectrometerDatabase::SpectrometerModel_S2000();
    }
    else if (Contains(deviceSerialNumber, "USB2+") || Contains(deviceSerialNumber, "USB+"))
    {
        return CSpectrometerDatabase::SpectrometerModel_USB2000Plus();
    }
    else if (Contains(deviceSerialNumber, "USB2"))
    {
        return CSpectrometerDatabase::SpectrometerModel_USB2000();
    }
    else if (Contains(deviceSerialNumber, "USB4C"))
    {
        return CSpectrometerDatabase::SpectrometerModel_USB4000();
    }
    else if (Contains(deviceSerialNumber, "HR2"))
    {
        return CSpectrometerDatabase::SpectrometerModel_HR2000();
    }
    else if (Contains(deviceSerialNumber, "HR4"))
    {
        return CSpectrometerDatabase::SpectrometerModel_HR4000();
    }
    else if (Contains(deviceSerialNumber, "QE"))
    {
        return CSpectrometerDatabase::SpectrometerModel_QE65000();
    }
    else if (Contains(deviceSerialNumber, "MAYAPRO") || Contains(deviceSerialNumber, "MAYP"))
    {
        return CSpectrometerDatabase::SpectrometerModel_MAYAPRO();
    }
    else if (Contains(deviceSerialNumber, "M1") && deviceSerialNumber.size() == 9)
    {
        return CSpectrometerDatabase::SpectrometerModel_AVASPEC();
    }
    else if (Contains(deviceSerialNumber, "FLM"))
    {
        return CSpectrometerDatabase::SpectrometerModel_FLAME();
    }
    else
    {
        return CSpectrometerDatabase::SpectrometerModel_Unknown();
    }
}

SpectrometerModel CSpectrometerDatabase::GetModel(const std::string& modelname)
{
    SpectrometerModel model = unknown;
    TryGetModel(modelname, model);
    return model;
}

bool CSpectrometerDatabase::TryGetModel(const std::string& modelName, SpectrometerModel& spectrometerModel) const
{
    for (const SpectrometerModel& entry : modelDb)
    {
        if (EqualsIgnoringCase(modelName, entry.modelName))
        {
            spectrometerModel = entry;
            return true;
        }
    }

    return false;
}

SpectrometerModel CSpectrometerDatabase::GetModel(int modelIndex)
{
    if ((unsigned int)modelIndex >= modelDb.size())
    {
        return unknown;
    }
    return modelDb[modelIndex];
}

int CSpectrometerDatabase::GetModelIndex(const std::string& modelname)
{
    for (size_t ii = 0; ii < modelDb.size(); ++ii)
    {
        if (EqualsIgnoringCase(modelname, modelDb[ii].modelName))
        {
            return (int)ii;
        }
    }

    return -1;
}

std::vector<std::string> CSpectrometerDatabase::ListModels() const
{
    std::vector<std::string> items;
    items.reserve(modelDb.size());

    for (const SpectrometerModel& entry : modelDb)
    {
        items.push_back(entry.modelName);
    }

    return items;
}

bool CSpectrometerDatabase::Exists(const std::string& modelName) const
{
    for (const SpectrometerModel& entry : modelDb)
    {
        if (EqualsIgnoringCase(modelName, entry.modelName))
        {
            return true;
        }
    }
    return false;
}

bool CSpectrometerDatabase::AddModel(const SpectrometerModel& newModel)
{
    if (Exists(newModel.modelName))
    {
        return false;
    }

    modelDb.push_back(newModel);

    return true;
}

double FullDynamicRangeForSpectrum(const CSpectrumInfo& info)
{
    SpectrometerModel model = CSpectrometerDatabase::GetInstance().GuessModelFromSerial(info.m_device);
    return model.FullDynamicRangeForSpectrum(info);
}

SpectrometerModel ResolveSpectrometerModel(const CSpectrumInfo& info)
{
    SpectrometerModel model;

    // "S2000" is the default model name in CSpectrumInfo, i.e. the model may not have been set.
    const bool isDefaultName = EqualsIgnoringCase(info.m_specModelName, "S2000");
    if (isDefaultName || !CSpectrometerDatabase::GetInstance().TryGetModel(info.m_specModelName, model))
    {
        model = CSpectrometerDatabase::GuessModelFromSerial(info.m_device);
    }

    model.averagesSpectra = model.averagesSpectra || info.m_average;

    return model;
}

}
