#include <SpectralEvaluation/File/File.h>
#include <SpectralEvaluation/Evaluation/CrossSectionData.h>
#include <SpectralEvaluation/Exceptions.h>
#include "catch.hpp"
#include "TestData.h"
#include <cstdio>
#include <fstream>

namespace novac
{
    TEST_CASE("ReadCrossSectionFile with simple two column cross section file", "[ReadCrossSectionFile][IntegrationTest][File]")
    {
        CCrossSectionData result;
        ReadCrossSectionFile(TestData::GetHighResolutionSO2CrossSectionFile(), result);

    REQUIRE(result.m_crossSection.size() == 1402);
    REQUIRE(result.m_waveLength.size() == 1402);

    REQUIRE(result.m_waveLength.front() == Approx(238.9581));
    REQUIRE(result.m_waveLength.back() == Approx(395.0267));

    REQUIRE(result.m_crossSection.front() == Approx(3.754169E-20));
    REQUIRE(result.m_crossSection.back() == Approx(2.358910E-22));
}

// TODO: Implement reading a text file containing comments as well
/* TEST_CASE("ReadCrossSectionFile with two column reference file from QDOAS", "[ReadCrossSectionFile][IntegrationTest]")
{
    CCrossSectionData result;
    ReadCrossSectionFile(TestData::GetQDoasConvolvedSO2CrossSectionFile(), result);

    REQUIRE(result.m_crossSection.size() == 2048);
    REQUIRE(result.m_waveLength.size() == 2048);

    REQUIRE(result.m_waveLength.front() == Approx(278.463139));
    REQUIRE(result.m_waveLength.back() == Approx(425.206534));

    REQUIRE(result.m_crossSection.front() == Approx(6.94286262e-19));
    REQUIRE(result.m_crossSection.back() == Approx(0.0));
}    */

TEST_CASE("ReadEntireFile - returns contents of file", "[ReadEntireFile][IntegrationTest][File]")
{
    // Arrange
    const std::string fileName = TestData::GetTemporaryTextFileName();

    SECTION("Text with several lines, without padding after the last line")
    {
        // The file is written in text mode, i.e. the line endings take up two bytes each on Windows.
        const std::string expected = "first line\nsecond line\nthird line\n";
        std::ofstream{ fileName } << expected;

        // Act
        const std::string result = ReadEntireFile(fileName);

        // Assert
        REQUIRE(expected.size() == result.size());
        REQUIRE(expected == result);
    }

    SECTION("Empty file")
    {
        std::ofstream{ fileName };

        // Act
        const std::string result = ReadEntireFile(fileName);

        // Assert
        REQUIRE(result.empty());
    }

    std::remove(fileName.c_str());
}

TEST_CASE("ReadEntireFile - throws FileIoException if file cannot be opened", "[ReadEntireFile][IntegrationTest][File]")
{
    const std::string fileName = TestData::GetTestDataDirectory() + "NoSuchFile.txt";

    REQUIRE_THROWS_AS(ReadEntireFile(fileName), FileIoException);
}
}
