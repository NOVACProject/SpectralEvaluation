#include "catch.hpp"
#include <string.h>
#include <SpectralEvaluation/Spectra/SpectrometerModel.h>
#include <SpectralEvaluation/Spectra/SpectrumInfo.h>

std::vector<double> CreateGaussian(double center, double sigma, const std::vector<double>& x); // located elsewhere

namespace novac
{
    TEST_CASE("GuessModelFromSerial correct result.", "[CSpectrometerDatabase][SpectrometerModel][GuessModelFromSerial]")
    {
        SECTION("D2J1840 is S2000")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("D2J1840");

            // Assert
            REQUIRE("S2000" == result.modelName);
        }

        SECTION("I2J4969 is S2000")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("I2J4969");

            // Assert
            REQUIRE("S2000" == result.modelName);
        }

        SECTION("I2P0093 is S2000")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("I2P0093");

            // Assert
            REQUIRE("S2000" == result.modelName);
        }

        SECTION("1904156M1 is AVASPEC")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("1904156M1");

            // Assert
            REQUIRE("AVASPEC" == result.modelName);
        }

        SECTION("FLMS14634 is FLAME")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("FLMS14634");

            // Assert
            REQUIRE("FLAME" == result.modelName);
        }

        // SECTION("H05705 is FLAME")
        // {
        //     const auto result = CSpectrometerDatabase::GuessModelFromSerial("H05705");
        //
        //     REQUIRE("FLAME" == result.modelName);
        // }

        SECTION("HR2B2203 is HR2000")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("HR2B2203");

            // Assert
            REQUIRE("HR2000" == result.modelName);
        }

        SECTION("MAYP11440 is MAYAPRO")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("MAYP11440");

            // Assert
            REQUIRE("MAYAPRO" == result.modelName);
        }

        SECTION("USB+U12835 is USB2000+")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("USB+U12835");

            // Assert
            REQUIRE("USB2000+" == result.modelName);
        }

        SECTION("USB2+F03188 is USB2000+")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("USB2+F03188");

            // Assert
            REQUIRE("USB2000+" == result.modelName);
        }

        SECTION("USB2+U12835 is USB2000+")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("USB2+U12835");

            // Assert
            REQUIRE("USB2000+" == result.modelName);
        }

        SECTION("USB2G789 is USB2000")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("USB2G789");

            // Assert
            REQUIRE("USB2000" == result.modelName);
        }

        SECTION("NOT SET is UNKNOWN")
        {
            // Act
            const auto result = CSpectrometerDatabase::GuessModelFromSerial("NOT SET");

            // Assert
            REQUIRE("UNKNOWN" == result.modelName);
        }
    }

    TEST_CASE("CSpectrometerDatabase - GetModel returns unknown model if name is not found", "[CSpectrometerDatabase][SpectrometerModel]")
    {
        // Arrange
        auto& database = CSpectrometerDatabase::GetInstance();

        SECTION("Known name, comparison is not case sensitive")
        {
            // Act
            const auto result = database.GetModel("usb2000+");

            // Assert
            REQUIRE("USB2000+" == result.modelName);
            REQUIRE(result.maximumIntensityForSingleReadout == Approx(65535.0));
        }

        SECTION("Unknown name")
        {
            // Act
            const auto result = database.GetModel("No such model");

            // Assert
            REQUIRE(result.IsUnknown());
            REQUIRE(result.maximumIntensityForSingleReadout == Approx(4095.0));
        }
    }

    TEST_CASE("SpectrometerModel - default model is a 12-bit device", "[SpectrometerModel]")
    {
        // Arrange
        const SpectrometerModel sut;

        // Act & Assert
        REQUIRE("S2000" == sut.modelName);
        REQUIRE(sut.maximumIntensityForSingleReadout == Approx(4095.0));
        REQUIRE_FALSE(sut.averagesSpectra);
    }

    TEST_CASE("CSpectrometerDatabase - TryGetModel tells if the model exists", "[CSpectrometerDatabase][SpectrometerModel]")
    {
        // Arrange
        const auto& database = CSpectrometerDatabase::GetInstance();
        SpectrometerModel model{ "Original", 1234, true, false };

        SECTION("Known name, comparison is not case sensitive")
        {
            // Act & Assert
            REQUIRE(database.TryGetModel("avaspec", model));
            REQUIRE("AVASPEC" == model.modelName);
            REQUIRE(model.maximumIntensityForSingleReadout == Approx(16383.0));
        }

        SECTION("Unknown name leaves the model unchanged")
        {
            // Act & Assert
            REQUIRE_FALSE(database.TryGetModel("No such model", model));
            REQUIRE("Original" == model.modelName);
            REQUIRE(model.maximumIntensityForSingleReadout == Approx(1234.0));
        }

        SECTION("Empty name is not found")
        {
            // Act & Assert
            REQUIRE_FALSE(database.TryGetModel("", model));
        }
    }

    TEST_CASE("ResolveSpectrometerModel - prefers model name over serial number", "[SpectrometerModel][ResolveSpectrometerModel]")
    {
        // Arrange
        CSpectrumInfo info;

        SECTION("Model name in database is used, even if the serial number gives another model")
        {
            // Arrange
            info.m_specModelName = "USB2000+";
            info.m_device = "I2J8549";

            // Act & Assert
            REQUIRE("USB2000+" == ResolveSpectrometerModel(info).modelName);
        }

        SECTION("Custom model in database is used")
        {
            // Arrange
            // The database is shared between all tests, the model may hence already have been added.
            CSpectrometerDatabase::GetInstance().AddModel(SpectrometerModel{ "ResolveTestCustomModel", 262143, true, false });
            info.m_specModelName = "ResolveTestCustomModel";
            info.m_device = "I2J8549";

            // Act
            const auto result = ResolveSpectrometerModel(info);

            // Assert
            REQUIRE("ResolveTestCustomModel" == result.modelName);
            REQUIRE(result.maximumIntensityForSingleReadout == Approx(262143.0));
        }

        SECTION("Default model name is ignored if the serial number is recognized")
        {
            // Arrange
            info.m_device = "2002126M1";

            // Act & Assert
            REQUIRE("AVASPEC" == ResolveSpectrometerModel(info).modelName);
        }

        SECTION("Model name which is not in database gives model from serial number")
        {
            // Arrange
            info.m_specModelName = "No such model";
            info.m_device = "MAYP11440";

            // Act & Assert
            REQUIRE("MAYAPRO" == ResolveSpectrometerModel(info).modelName);
        }

        SECTION("Neither name nor serial number is recognized gives unknown model")
        {
            // Arrange
            info.m_specModelName = "No such model";
            info.m_device = "NOT SET";

            // Act & Assert
            REQUIRE(ResolveSpectrometerModel(info).IsUnknown());
        }
    }

    TEST_CASE("ResolveSpectrometerModel - averages if model or spectrum is averaged", "[SpectrometerModel][ResolveSpectrometerModel]")
    {
        // Arrange
        CSpectrumInfo info;

        SECTION("Co-adding model and spectrum not marked as average")
        {
            // Arrange
            info.m_specModelName = "USB2000+";

            // Act & Assert
            REQUIRE_FALSE(ResolveSpectrometerModel(info).averagesSpectra);
        }

        SECTION("Co-adding model and spectrum marked as average")
        {
            // Arrange
            info.m_specModelName = "USB2000+";
            info.m_average = true;

            // Act & Assert
            REQUIRE(ResolveSpectrometerModel(info).averagesSpectra);
        }

        SECTION("Averaging model")
        {
            // Arrange
            info.m_specModelName = "FLAME";

            // Act & Assert
            REQUIRE(ResolveSpectrometerModel(info).averagesSpectra);
        }
    }
}
