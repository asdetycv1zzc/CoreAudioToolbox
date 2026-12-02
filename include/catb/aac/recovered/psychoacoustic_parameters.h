#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PARAMETERS_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PARAMETERS_H

#include "analysis_input.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct PamModelTuningRecord {
    float curveValues[8];
    float profile0OtherChannels;
    float profileNonzeroOtherChannels;
    float profile0SingleChannel;
    float profileNonzeroSingleChannel;
    std::uint32_t value30;
    std::uint32_t value34;
};

struct PamModelFrequencyChoice {
    float threshold;
    std::uint32_t reserved04;
    const PamModelTuningRecord* records;
};

struct PamModelRawCoefficientRow {
    std::uint32_t words[6];
};

struct PamModelModeCoefficientRow {
    float rampSpan;
    float rampCenter;
    std::uint32_t words[4];
};

struct PamModelClassCurveRow {
    float values[7];
};

struct PamModelScaleFrequencyRecord {
    float threshold;
    float field04;
    float field08;
    float field0C;
};

struct PamModelBandTableView {
    std::uint16_t edgeCount;
    const std::uint16_t* edges;
};

// The native 0x208-byte caller scratch proves these accepted limits; the
// initializer still uses the exact edgeCount returned by the selected table.
inline constexpr std::size_t kPamLongBandCountLimit = 52;
inline constexpr std::size_t kPamShortBandCountLimit = 15;
// 0x180401930 reserves 188 floats for each native partition scratch array.
inline constexpr std::int32_t kPamPartitionCountLimit = 188;

struct PamModelNativeData {
    // [0x18063ae2c, 0x18063afa0): 93 captured DWORDs.
    const std::uint32_t* floatWords63AE2C;
    std::size_t floatWordCount63AE2C;
    double doubleValue633408;
    float floatValue635B7C;
    float floatValue636920;
    float floatValue636948;
    float floatValue636950;
    const float* vectorValues635FC0;
    std::size_t vectorValueCount635FC0;
    float floatValue6370D8;
    float floatValue6372B0;
    float floatValue6372B4;
    float floatValue6374B8;
    float floatValue6374C4;
    float floatValue6374C8;
    float floatValue6374E4;
    float floatValue6374E8;
    float floatValue63BFE4;
    float floatValue641830;
    float floatValue641840;
    float floatValue641844;
    float floatValue641848;
    // 13 DWORDs from 0x180637c24 through sentinel 0x180637c54.
    const std::int32_t* frequencyClassBoundaries;
    std::size_t frequencyClassBoundaryCount;
    const std::int8_t* classBiases637DB8;
    std::size_t classBiasCount637DB8;
    float floatValue63F600;
    float floatValue63F608;
};

// Spans are exact captured native tables, not AAC-default substitutes. The
// 0x63ae2c scalar DWORD view is 93 words; the frequency boundaries cover 13
// DWORDs through sentinel 0x637c54 and classBiases is 12 signed bytes. The
// class map is 30x12; raw/mode/class-curve rows cover mapped classes 0..27;
// tuningChoices has seven records with 28 tuning rows each; tuningCurveKnots
// has eight values. Auxiliary-input tables use eight bitrate thresholds, 24
// five-DWORD rows and 24 four-float scale rows. Native scalar spans must cover
// their named address ranges. curveEncodeWords is the captured 64-DWORD prefix
// consumed at indices 0..63; the full 0x7f8b40 data-symbol extent is unknown.
struct PamModelStaticTables {
    PamModelNativeData nativeData;
    const PamModelFrequencyChoice* tuningChoices;
    std::size_t tuningChoiceCount;
    std::size_t tuningRecordCountPerChoice;
    const PamModelScaleFrequencyRecord* scaleChoices;
    std::size_t scaleChoiceCount;
    const std::uint8_t* classMap;
    std::size_t classMapRows;
    std::size_t classMapColumns;
    const PamModelRawCoefficientRow* rawCoefficientRows;
    std::size_t rawCoefficientRowCount;
    const PamModelModeCoefficientRow* modeCoefficientRows;
    std::size_t modeCoefficientRowCount;
    const PamModelClassCurveRow* classCurveRows;
    std::size_t classCurveRowCount;
    const float* tuningCurveKnots;
    std::size_t tuningCurveKnotCount;
    const std::uint32_t* curveEncodeWords;
    std::size_t curveEncodeWordCount;
    const std::int32_t* auxiliaryBitrateThresholds;
    std::size_t auxiliaryBitrateThresholdCount;
    const std::uint32_t* auxiliaryRateWords;
    std::size_t auxiliaryRateWordCount;
    const float* auxiliaryScaleRows;
    std::size_t auxiliaryScaleRowCount;
};

struct PamModelInitializationParameters {
    std::int32_t channelCount;
    std::int32_t frameLength;
    float sampleRate;
    float convertedRate;
    std::int32_t bitRate;
    // Raw EEB20 arg6; F23B0 treats a nonzero value as an opaque read-only byte pointer.
    std::uint64_t options;
    AnalysisInputConfiguration* auxiliaryInputConfiguration;
    std::uint16_t wordOption;
    std::int32_t field110Value;
    std::uint8_t profileFlag;
    std::uint8_t byteOption;
    float stateScale;
    std::int32_t field118Value;
};

using PamModelAllocateBytes = void* (*)(long long byteCount, void** allocationError);
using PamModelAllocateArray = void* (*)(
    long long elementCount, unsigned long long elementSize, void** allocationError);
using PamModelReleaseAllocation = void (*)(void* allocation);
using PamModelErrorFactory = void* (*)(
    const char* fileName, int line, const char* functionName,
    const char* format, ...);
using PamModelAllocationErrorWrapper = void* (*)(
    const char* fileName, int line, const char* functionName, void* error);
using PamModelBandTableLookup = const PamModelBandTableView* (*)(
    int frameLength, float sampleRate, int blockType);
using PamModelScalarLogarithm = double (*)(double value);
using PamModelScalarPower = float (*)(float base, float exponent);
using PamModelScalarRound = double (*)(double value);

struct PamModelInitializationServices {
    PamModelStaticTables tables;
    PamModelAllocateBytes allocateBytes;
    PamModelAllocateArray allocateArray;
    PamModelReleaseAllocation releaseAllocation;
    PamModelErrorFactory createError;
    PamModelAllocationErrorWrapper wrapAllocationError;
    PamModelBandTableLookup lookupBandTable;
    PamModelScalarLogarithm logarithm;
    PamModelScalarPower power;
    PamModelScalarRound round;
};

class PsychoacousticParametersOwner final {
public:
    PsychoacousticParametersOwner() noexcept = default;
    ~PsychoacousticParametersOwner();

    PsychoacousticParametersOwner(const PsychoacousticParametersOwner&) = delete;
    PsychoacousticParametersOwner& operator=(const PsychoacousticParametersOwner&) = delete;
    PsychoacousticParametersOwner(PsychoacousticParametersOwner&&) = delete;
    PsychoacousticParametersOwner& operator=(PsychoacousticParametersOwner&&) = delete;

    void Release() noexcept;
    bool Empty() const noexcept;

private:
    friend void* InitializeOwnedPsychoacousticParameters(
        PsychoacousticParametersOwner&, void*, const PamModelInitializationParameters&,
        const PamModelInitializationServices&);

    static constexpr std::size_t kAllocationCapacity = 35;
    void* allocations_[kAllocationCapacity]{};
    std::size_t allocationCount_{};
    PamModelReleaseAllocation releaseAllocation_{};
    void* modelState_{};
};

// modelState is caller-owned zero-filled 0x1c8 storage. owner must be empty on
// entry and owns only the numeric arrays allocated while that storage is initialized;
// it must outlive all use of those arrays. A failed initialization leaves modelState
// partial and must be discarded; the owner still releases every successful allocation.
void* InitializeOwnedPsychoacousticParameters(
    PsychoacousticParametersOwner& owner,
    void* modelState,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services);

// Original CBR post-packet tuning update 3EA430's selector-zero branch.
void UpdatePamCbrTuningSelectorZero(
    void* modelState, void* bitstreamState, bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services);

// Original ABR post-packet tuning update 3EA600, selected by 3EA430 for
// encoder+364 == 2. Requires 3F2A50's packet statistics to be updated first.
void UpdatePamAbrTuningSelectorZero(
    void* modelState, void* bitstreamState, bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services);

// Original CVBR post-packet tuning update 3EA7E0, selected by 3EA430 for
// encoder+364 == 1. Requires the initialized model and bitstream state, with
// 3F2A50's packet statistics already updated. Silent frames make no change.
void UpdatePamCvbrTuningSelectorZero(
    void* modelState, void* bitstreamState, bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services);

}  // namespace catb::aac::recovered

#endif
