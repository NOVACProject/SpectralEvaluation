#include "catch.hpp"
#include <SpectralEvaluation/Spectra/SpectrometerModel.h>
#include <SpectralEvaluation/Spectra/Spectrum.h>
#include <limits>

namespace novac
{

// A 12-bit spectrometer which sums (co-adds) its readouts, recognized by the serial number I2J8549.
static const SpectrometerModel coAddingModel{ "S2000", 4095, false, false };

// A 16-bit spectrometer which averages its readouts.
static const SpectrometerModel averagingModel{ "Averaging", 65535, false, true };

static CSpectrum CreateSpectrum(double peakIntensity, long numberOfReadouts)
{
    CSpectrum spectrum;
    spectrum.m_length = 100;
    for (long ii = 0; ii < spectrum.m_length; ++ii)
    {
        spectrum.m_data[ii] = 0.0;
    }
    spectrum.m_data[50] = peakIntensity;
    spectrum.m_info.m_numSpec = numberOfReadouts;
    spectrum.m_info.m_peakIntensity = static_cast<float>(peakIntensity);
    return spectrum;
}

TEST_CASE("FullDynamicRangeForSpectrum - returns range for all readouts in spectrum", "[SpectrumSaturation]")
{
    // Arrange
    CSpectrumInfo info;
    info.m_numSpec = 15;

    SECTION("Co-adding model gives single readout range times number of readouts")
    {
        // Act & Assert
        REQUIRE(coAddingModel.FullDynamicRangeForSpectrum(info) == Approx(15 * 4095.0));
    }

    SECTION("Averaging model gives single readout range")
    {
        // Act & Assert
        REQUIRE(averagingModel.FullDynamicRangeForSpectrum(info) == Approx(65535.0));
    }

    SECTION("Averaging model without number of readouts gives single readout range")
    {
        // Arrange
        info.m_numSpec = 0;

        // Act & Assert
        REQUIRE(averagingModel.FullDynamicRangeForSpectrum(info) == Approx(65535.0));
    }
}

TEST_CASE("FullDynamicRangeForSpectrum - without model uses serial number only", "[SpectrumSaturation]")
{
    // Arrange
    CSpectrumInfo info;
    info.m_numSpec = 10;

    SECTION("Known serial number")
    {
        // Arrange
        info.m_device = "USB2+U12835";

        // Act & Assert
        REQUIRE(FullDynamicRangeForSpectrum(info) == Approx(10 * 65535.0));
    }

    SECTION("Known serial number and a conflicting model name, the model name is ignored")
    {
        // Arrange
        info.m_device = "I2J8549";
        info.m_specModelName = "USB2000+";

        // Act & Assert
        REQUIRE(FullDynamicRangeForSpectrum(info) == Approx(10 * 4095.0));
    }

    SECTION("Unknown serial number gives the range of the unknown model")
    {
        // Arrange
        info.m_device = "NOT SET";

        // Act & Assert
        REQUIRE(FullDynamicRangeForSpectrum(info) == Approx(10 * 4095.0));
    }
}

TEST_CASE("GetMaximumSaturationRatioOfSpectrum - returns peak relative to full dynamic range", "[SpectrumSaturation]")
{
    SECTION("Co-adding model")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(0.5 * 4095.0 * 15, 15);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, coAddingModel) == Approx(0.5));
    }

    SECTION("Averaging model")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(0.5 * 65535.0, 15);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, averagingModel) == Approx(0.5));
    }

    SECTION("Only includes the requested pixels")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(4095.0, 1);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, coAddingModel, 10, 40) == Approx(0.0));
    }

    SECTION("Without model, uses the model name of the spectrum")
    {
        // Arrange
        CSpectrum spectrum = CreateSpectrum(0.5 * 65535.0 * 15, 15);
        spectrum.m_info.m_specModelName = "USB2000+";

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum) == Approx(0.5));
    }

    SECTION("Without model and with a model name which is not in the database, assumes a 12-bit device")
    {
        // Arrange
        CSpectrum spectrum = CreateSpectrum(0.5 * 4095.0 * 15, 15);
        spectrum.m_info.m_specModelName = "No such model";

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum) == Approx(0.5));
    }
}

TEST_CASE("NumberOfReadouts - returns number of readouts in spectrum if set", "[SpectrumSaturation]")
{
    // Arrange
    CSpectrumInfo info;
    info.m_numSpec = 15;
    info.m_peakIntensity = 100.0F;

    // Act & Assert
    REQUIRE(coAddingModel.NumberOfReadouts(info) == 15);
}

TEST_CASE("NumberOfReadouts - estimates missing number of readouts from peak intensity", "[SpectrumSaturation]")
{
    // Arrange
    CSpectrumInfo info;
    info.m_numSpec = 0;

    SECTION("Peak below range of one readout gives one")
    {
        // Arrange
        info.m_peakIntensity = 2000.0F;

        // Act & Assert
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 1);
    }

    SECTION("Peak above range of one readout gives the smallest possible number")
    {
        // Arrange
        info.m_peakIntensity = 2.5F * 4095.0F;

        // Act & Assert
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 3);
    }

    SECTION("Saturated spectrum gives actual number of readouts")
    {
        // Arrange
        info.m_peakIntensity = 15.0F * 4095.0F;

        // Act & Assert
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 15);
    }

    SECTION("Saturated spectrum with range marginally above the model gives actual number of readouts")
    {
        // Arrange
        info.m_peakIntensity = 15.0F * 4096.0F;

        // Act & Assert
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 15);
    }

    SECTION("Missing, negative and not finite peak intensities give one")
    {
        // Act & Assert
        info.m_peakIntensity = 0.0F;
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 1);

        info.m_peakIntensity = -100.0F;
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 1);

        info.m_peakIntensity = std::numeric_limits<float>::infinity();
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 1);

        info.m_peakIntensity = std::numeric_limits<float>::quiet_NaN();
        REQUIRE(coAddingModel.NumberOfReadouts(info) == 1);
    }

    SECTION("Very large peak intensity gives largest possible number")
    {
        // Arrange
        info.m_peakIntensity = std::numeric_limits<float>::max();

        // Act & Assert
        REQUIRE(coAddingModel.NumberOfReadouts(info) == std::numeric_limits<int>::max());
    }
}

TEST_CASE("GetMaximumSaturationRatioOfSpectrum - spectrum without number of readouts is not reported as saturated", "[SpectrumSaturation]")
{
    SECTION("One readout")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(0.5 * 4095.0, 0);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, coAddingModel) == Approx(0.5));
    }

    SECTION("Several readouts")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(2.4 * 4095.0, 0);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, coAddingModel) == Approx(0.8));
    }

    SECTION("Completely dark spectrum")
    {
        // Arrange
        const CSpectrum spectrum = CreateSpectrum(0.0, 0);

        // Act & Assert
        REQUIRE(GetMaximumSaturationRatioOfSpectrum(spectrum, coAddingModel) == Approx(0.0));
    }
}

}
