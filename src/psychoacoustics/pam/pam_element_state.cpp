#include "pam_element_state.h"

#include "detail/pam_storage.h"

#include "psychoacoustic_native_data.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <immintrin.h>  // Retained CPU-specific dependency.
#include <new>

namespace catb::aac::recovered {

struct OwnedPsychoacousticElementTools {
    PsychoacousticElementToolNativeState* native = nullptr;
    unsigned char* records = nullptr;
    void* sharedSelectionContext = nullptr;
    void* sharedSelectionContextSlot = nullptr;
};

namespace {

constexpr std::size_t kAlignment = 16;
constexpr std::size_t kSelectionPayloadBytes = 0x228;
constexpr std::size_t kRefinementPayloadBytes = 0x2A08;
constexpr std::size_t kRefinementSubobjectBytes = 0x78;
constexpr std::int32_t kSupportedFrameLength = 1024;
constexpr std::uint32_t kSupportedProfileWord = 0x17u;
constexpr std::uint32_t kSupportedProfileWordWithShortBranch = 2u;
constexpr std::uint32_t kSupportedProfileWordAlternate = 0x27u;
constexpr std::uint32_t kMaximumLongBandCount = 52u;
constexpr std::uint32_t kMaximumShortBandCount = 15u;
constexpr std::uint32_t kNativeFloatHalf = 0x3F000000u;
constexpr std::uint32_t kNativeFloatOnePointTwo = 0x3F99999Au;
constexpr std::uint32_t kNativeFloatOne = 0x3F800000u;
constexpr std::uint32_t kNativeIntMinimum = 0x80000000u;
constexpr std::uint32_t kNativeStereoGateLowerSampleRate = 0x4679FC00u;
constexpr std::uint32_t kNativeStereoGateUpperSampleRate = 0x473B8100u;
constexpr std::uint32_t kNativeBitrateScaleWord = 0x477A0000u;
constexpr std::uint32_t kNativeBitrateScaleLimit = 64000u;
constexpr std::uint32_t kNativeSharedThresholdBits = 0x468CA000u;
constexpr std::uint32_t kNativeShortScaleBits = 0x3E000000u;
constexpr std::size_t kSharedSelectionContextBytes = 0x3CC;
constexpr std::size_t kStereoSelectionContextBytes = 0x70;
constexpr std::size_t kStereoSelectionContextWords = 28;
using StereoSelectionContext =
    std::uint32_t[kStereoSelectionContextWords];

alignas(16) constexpr StereoSelectionContext kStereoSelectionTablesAtLeast48000[4] = {
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     0x3E4CCCCDu, 0x3E4CCCCDu, 0x3DCCCCCDu, 0, 0,
     0x3ECCCCCDu, 0x3E99999Au, 0x3E4CCCCDu, 0x3DCCCCCDu, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     0x3E4CCCCDu, 0x3E4CCCCDu, 0x3DCCCCCDu, 0, 0, 0x3ECCCCCDu,
     0x3E99999Au, 0x3E4CCCCDu, 0x3DCCCCCDu, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0,
     0, 0, 0x3F800000u, 0xBF333333u, 0xBF333333u, 0xBF000000u,
     0, 0x3F800000u, 0xBF333333u, 0xBF333333u, 0xBF19999Au, 0,
     0x3F800000u, 0xBF19999Au, 0xBF333333u, 0xBF19999Au,
     0, 0, 0, 0},
    {0, 0, 0, 0,
     0, 0, 0, 0, 0, 0, 0x3F800000u, 0xBF333333u,
     0xBF333333u, 0xBF000000u, 0, 0x3F800000u,
     0xBF333333u, 0xBF333333u, 0xBF19999Au, 0,
     0x3F800000u, 0xBF19999Au, 0xBF333333u, 0xBF19999Au,
     0, 0, 0, 0},
};

alignas(16) constexpr StereoSelectionContext kStereoSelectionTablesBelow48000[4] = {
    // 63F800: the fourth row starts with the native 0.1 coefficient.
    {0, 0, 0, 0, 0,
     0, 0, 0, 0, 0,
     0, 0, 0, 0, 0,
     0x3DCCCCCDu, 0, 0, 0, 0,
     0x3E4CCCCDu, 0x3DCCCCCDu, 0, 0, 0,
     0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     0x3DCCCCCDu, 0, 0, 0, 0, 0x3E4CCCCDu, 0x3DCCCCCDu,
     0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0,
     0, 0, 0x3F800000u, 0xBEB33333u, 0xBEB33333u, 0xBE19999Au,
     0, 0x3F800000u, 0xBEB33333u, 0xBEB33333u, 0xBE800000u, 0,
     0x3F800000u, 0xBE800000u, 0xBEB33333u, 0xBE800000u, 0, 0, 0, 0},
    // 63F950: five matrix rows followed by three captured trailing words.
    {0, 0, 0, 0, 0,
     0, 0, 0, 0, 0,
     0x3F800000u, 0xBEB33333u, 0xBEB33333u, 0xBE19999Au, 0,
     0x3F800000u, 0xBEB33333u, 0xBEB33333u, 0xBE800000u, 0,
     0x3F800000u, 0xBE800000u, 0xBEB33333u, 0xBE800000u, 0,
     0, 0, 0x3E051EB8u},
};
static_assert(sizeof(StereoSelectionContext) == kStereoSelectionContextBytes);

struct alignas(16) StereoSelectionFloatStorage {
    float matrices[4][kStereoSelectionContextWords];

    explicit StereoSelectionFloatStorage(const StereoSelectionContext (&words)[4]) noexcept
    {
        std::memcpy(matrices, words, sizeof(matrices));
    }
};

StereoSelectionFloatStorage kStereoSelectionFloatTablesAtLeast48000{
    kStereoSelectionTablesAtLeast48000};
StereoSelectionFloatStorage kStereoSelectionFloatTablesBelow48000{
    kStereoSelectionTablesBelow48000};
constexpr std::uint32_t kNativeRefinementByteGroupCount = 4u;
constexpr std::uint32_t kNativeRefinementGroupEntries = 30u;
constexpr std::uint32_t kNativeRefinementEntryCount =
    kNativeRefinementByteGroupCount * kNativeRefinementGroupEntries;
constexpr std::uint32_t kNativeRefinementGroupStride = 0x78u;
constexpr std::uint32_t kNativeRefinementSentinelFirst = 0x496u;
constexpr std::uint32_t kNativeRefinementSentinelLast = 0x4C9u;
constexpr char kNativeToolMainSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\toolmain.c";
constexpr char kNativeIntensitySource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\intensity.c";
constexpr char kHostSource[] = "recovered/pam_element_state";

constexpr std::uint32_t kSampleRateWords[16] = {
    0x00017700u, 0x00015888u, 0x0000FA00u, 0x0000BB80u,
    0x0000AC44u, 0x00007D00u, 0x00005DC0u, 0x00005622u,
    0x00003E80u, 0x00002EE0u, 0x00002B11u, 0x00001F40u,
    0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu};
static_assert(sizeof(kSampleRateWords) / sizeof(kSampleRateWords[0]) == 16);

const PsychoacousticElementStaticData kStaticData = {
    kSampleRateWords,
    sizeof(kSampleRateWords) / sizeof(kSampleRateWords[0]),
    kNativeBitrateScaleWord};

template <class T>
T load(const void* base, std::size_t offset = 0) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <class T>
void store(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

void* allocateZeroed(std::size_t bytes) noexcept
{
    void* const allocation =
        ::operator new(bytes, std::align_val_t{kAlignment}, std::nothrow);
    if (allocation != nullptr)
        std::memset(allocation, 0, bytes);
    return allocation;
}

void release(void* allocation) noexcept
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t floatBits(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

float addFloat32(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}

float multiplyFloat32(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}

float divideFloat32(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}

std::int32_t signedWord(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

bool nativeProfileSkipsShortBranch(std::uint32_t profileWord) noexcept
{
    return ((profileWord - 0x17u) & 0xFFFFFFEFu) == 0;
}

bool supportedNativeProfile(std::uint32_t profileWord) noexcept
{
    return profileWord == kSupportedProfileWordWithShortBranch ||
        profileWord == kSupportedProfileWord ||
        profileWord == kSupportedProfileWordAlternate;
}

bool supportedSampleRate(float sampleRate) noexcept
{
    for (std::size_t index = 0; index < kStaticData.sampleRateWordCount; ++index) {
        const std::int32_t rate = signedWord(kStaticData.sampleRateWords[index]);
        if (rate > 0 && sampleRate == static_cast<float>(rate))
            return true;
    }
    return false;
}

void* makeError(const PsychoacousticElementToolParameters& parameters,
                const char* source, int line, const char* message) noexcept
{
    if (parameters.createError == nullptr)
        return nullptr;
    return parameters.createError(source, line, "CreateOwnedPsychoacousticElementTools",
                                  "%s", message);
}

void* reportNativeError(const PsychoacousticElementToolParameters& parameters,
                        int line, void* error) noexcept
{
    if (parameters.reportError == nullptr)
        return error;
    return parameters.reportError(kNativeToolMainSource, line, nullptr, error);
}

void destroyRefinementPayload(void* payload) noexcept
{
    if (payload == nullptr)
        return;
    release(load<void*>(payload, 0x29F0));
    release(load<void*>(payload, 0x29F8));
    release(payload);
}

void destroy(OwnedPsychoacousticElementTools* owner) noexcept
{
    if (owner == nullptr)
        return;
    if (owner->records != nullptr && owner->native != nullptr) {
        for (std::int32_t index = 0; index < owner->native->elementCount; ++index) {
            unsigned char* const record = owner->records +
                static_cast<std::size_t>(index) *
                    kPsychoacousticElementNativeRecordBytes;
            if (load<std::int32_t>(record) != 1)
                continue;
            release(load<void*>(record, 0x40));
            destroyRefinementPayload(load<void*>(record, 0x48));
        }
    }
    if (owner->sharedSelectionContextSlot != nullptr)
        store(owner->sharedSelectionContextSlot, 0, static_cast<void*>(nullptr));
    release(owner->sharedSelectionContext);
    release(owner->records);
    release(owner->native);
    delete owner;
}

void* makeOutOfMemoryError(
    const PsychoacousticElementToolParameters& parameters,
    const char* source, int line) noexcept
{
    return makeError(parameters, source, line, "out of memory");
}

bool highModeSelectionMayNeedSharedConfiguration(
    const PsychoacousticElementToolParameters& parameters) noexcept;

bool initializeHighModeSelectionPayload(
    void* payload, const PsychoacousticElementToolParameters& parameters,
    bool* sharedConfigurationNeeded) noexcept
{
    if (!highModeSelectionMayNeedSharedConfiguration(parameters))
        return true;

    const auto* const core =
        static_cast<const unsigned char*>(parameters.nativeCore);
    const void* const configuration = load<const void*>(core, 0x08);
    if (configuration == nullptr)
        return false;
    const void* const model = load<const void*>(configuration, 0x08);
    if (model == nullptr)
        return false;
    const void* const contextA = load<const void*>(model, 0xB0);
    const void* const contextB = load<const void*>(model, 0xB8);
    if (contextA == nullptr || contextB == nullptr)
        return false;

    store(payload, 0x04, kNativeFloatOne);
    store(payload, 0x1F0, std::uint32_t{1});
    store(payload, 0x1F8, contextA);
    store(payload, 0x200, contextB);
    const auto& contexts = parameters.rawParameter8 < 48000u
        ? kStereoSelectionFloatTablesBelow48000 : kStereoSelectionFloatTablesAtLeast48000;
    for (std::size_t index = 0; index < 4; ++index)
        store(payload, 0x208 + index * sizeof(void*), contexts.matrices[index]);
    *sharedConfigurationNeeded = true;
    return true;
}

bool allocateSelectionPayload(
    void** out, const PsychoacousticElementToolParameters& parameters,
    bool* sharedConfigurationNeeded, void** error) noexcept
{
    void* const payload = allocateZeroed(kSelectionPayloadBytes);
    if (payload == nullptr) {
        *error = makeOutOfMemoryError(parameters, kHostSource, 0);
        return false;
    }

    ::new (payload) detail::PamStereoSelectionStorage;
    store(payload, 0x00, kNativeFloatHalf);
    store(payload, 0x04, kNativeFloatOnePointTwo);
    store(payload, 0x08, std::uint32_t{0});
    store(payload, 0x0C, std::uint8_t{1});
    if (!initializeHighModeSelectionPayload(
            payload, parameters, sharedConfigurationNeeded)) {
        release(payload);
        *error = makeError(parameters, kHostSource, 0,
                           "missing high-mode stereo selection context");
        return false;
    }
    *out = payload;
    return true;
}

const void* getSfbHeader(const void* configurationSlot,
                         std::uint32_t channelIndex,
                         std::uint32_t planIndex) noexcept
{
    const std::size_t planOffset =
        (static_cast<std::size_t>(channelIndex) * 6u + planIndex) * sizeof(void*);
    const void* const plan = load<const void*>(configurationSlot, planOffset);
    return plan == nullptr ? nullptr : load<const void*>(plan);
}

const void* getChannelConfigurationSlot(const void* nativeCore,
                                        std::uint32_t channelIndex) noexcept
{
    const std::size_t sideOffset = 0xD0u +
        static_cast<std::size_t>(channelIndex) * sizeof(void*);
    const void* const sideRecord = load<const void*>(nativeCore, sideOffset);
    return sideRecord == nullptr ? nullptr : load<const void*>(sideRecord);
}

bool validRefinementContext(
    const PsychoacousticElementToolParameters& parameters,
    std::uint32_t channelIndex, bool needsShortBranch,
    const void** configurationSlotOut, const void** longHeaderOut,
    const void** shortHeaderOut) noexcept
{
    const auto* const core =
        static_cast<const unsigned char*>(parameters.nativeCore);
    const void* const configuration = load<const void*>(core, 0x08);
    if (configuration == nullptr)
        return false;

    const void* const configurationSlot =
        getChannelConfigurationSlot(core, channelIndex);
    if (configurationSlot !=
        static_cast<const unsigned char*>(configuration) + 0x08)
        return false;

    const void* const auxiliary = load<const void*>(configurationSlot);
    if (auxiliary == nullptr)
        return false;
    const void* const longHeader = getSfbHeader(
        configurationSlot, channelIndex, 5u);
    if (longHeader == nullptr)
        return false;
    const std::uint32_t longBandCount = load<std::uint16_t>(longHeader, 0x02);
    if (longBandCount == 0 || longBandCount > kMaximumLongBandCount)
        return false;

    const void* shortHeader = nullptr;
    if (needsShortBranch) {
        shortHeader = getSfbHeader(configurationSlot, channelIndex, 6u);
        if (shortHeader == nullptr)
            return false;
        const std::uint32_t shortBandCount =
            load<std::uint16_t>(shortHeader, 0x02);
        if (shortBandCount == 0 || shortBandCount > kMaximumShortBandCount ||
            load<const void*>(auxiliary, 0xB8) == nullptr)
            return false;
    }

    *configurationSlotOut = configurationSlot;
    *longHeaderOut = longHeader;
    *shortHeaderOut = shortHeader;
    return true;
}

void* buildSharedPsychoacousticSelectionContext(
    const PsychoacousticElementToolParameters& parameters,
    OwnedPsychoacousticElementTools* owner,
    const bool needsShortBranch) noexcept
{
    const auto* const core =
        static_cast<const unsigned char*>(parameters.nativeCore);
    const auto* const configuration =
        static_cast<const unsigned char*>(load<const void*>(core, 0x08));
    if (configuration == nullptr)
        return makeError(parameters, kHostSource, 0,
                         "missing native psychoacoustic configuration");

    const void* configurationSlot = nullptr;
    const void* longHeader = nullptr;
    const void* shortHeader = nullptr;
    if (!validRefinementContext(parameters, 0, needsShortBranch,
                                &configurationSlot, &longHeader, &shortHeader))
        return makeError(parameters, kHostSource, 0,
                         "missing SFB data for stereo selection context");

    const std::uint32_t longBandCount = load<std::uint16_t>(longHeader, 0x02);
    if (longBandCount == 0 || longBandCount > kMaximumLongBandCount)
        return makeError(parameters, kHostSource, 0,
                         "invalid long SFB data for stereo selection context");
    const std::uint32_t shortBandCount = needsShortBranch
        ? load<std::uint16_t>(shortHeader, 0x02) : 0;
    if (needsShortBranch &&
        (shortBandCount == 0 || shortBandCount > kMaximumShortBandCount))
        return makeError(parameters, kHostSource, 0,
                         "invalid short SFB data for stereo selection context");

    void* const context = allocateZeroed(kSharedSelectionContextBytes);
    if (context == nullptr)
        return makeError(parameters, kHostSource, 0,
                         "out of memory for stereo selection context");

    ::new (context) float[kSharedSelectionContextBytes / sizeof(float)];
    const float half = floatFromBits(kNativeFloatHalf);
    const float rateScale = multiplyFloat32(parameters.sampleRate, half);
    for (std::uint32_t index = 0; index < kMaximumLongBandCount; ++index) {
        const float lower = static_cast<float>(
            load<std::uint16_t>(longHeader, 0x06u + index * 2u));
        const float upper = static_cast<float>(
            load<std::uint16_t>(longHeader, 0x6Eu + index * 2u));
        float value = multiplyFloat32(lower, half);
        value = addFloat32(value, upper);
        value = addFloat32(value, half);
        value = multiplyFloat32(value, rateScale);
        value = divideFloat32(value, static_cast<float>(parameters.frameLength));
        store(context, index * sizeof(float), value);
    }
    store(context, 0x3C0u, parameters.sampleRate);
    store(context, 0x3C4u, 0.0F);

    const float threshold = floatFromBits(kNativeSharedThresholdBits);
    std::uint32_t longSplit = 0;
    while (longSplit < longBandCount &&
           load<float>(context, static_cast<std::size_t>(longSplit) * sizeof(float)) <
               threshold)
        ++longSplit;
    store(context, 0x3C8u, static_cast<float>(longSplit));

    if (needsShortBranch) {
        const float frameScale = multiplyFloat32(
            static_cast<float>(parameters.frameLength),
            floatFromBits(kNativeShortScaleBits));
        for (std::uint32_t row = 0; row < 4; ++row) {
            for (std::uint32_t column = 0; column < 13; ++column) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * 0x1Au;
                const std::size_t columnOffset = static_cast<std::size_t>(column) * 2u;
                const float lower = static_cast<float>(load<std::uint16_t>(
                    shortHeader, 0x06u + rowOffset + columnOffset));
                const float upper = static_cast<float>(load<std::uint16_t>(
                    shortHeader, 0x6Eu + rowOffset + columnOffset));
                float value = multiplyFloat32(lower, half);
                value = addFloat32(value, upper);
                value = addFloat32(value, half);
                value = multiplyFloat32(value, rateScale);
                value = divideFloat32(value, frameScale);
                const std::size_t outputOffset = 0x1E0u +
                    static_cast<std::size_t>(row) * 0x34u +
                    static_cast<std::size_t>(column) * sizeof(float);
                store(context, outputOffset, value);
            }
        }

        std::uint32_t shortSplit = 0;
        while (shortSplit < shortBandCount &&
               load<float>(context, 0x1E0u +
                   static_cast<std::size_t>(shortSplit) * sizeof(float)) < threshold)
            ++shortSplit;
        store(context, 0x3C4u, static_cast<float>(shortSplit));
    }

    void* const slot = const_cast<unsigned char*>(configuration) + 0x190;
    if (load<void*>(slot) != nullptr) {
        release(context);
        return makeError(parameters, kHostSource, 0,
                         "stereo selection context slot is already occupied");
    }
    owner->sharedSelectionContext = context;
    owner->sharedSelectionContextSlot = slot;
    store(slot, 0, context);
    (void)configurationSlot;
    return nullptr;
}

void buildLongToShortBandMap(void* payload, const void* longHeader,
                             const void* shortHeader) noexcept
{
    const auto* const longEdges =
        static_cast<const unsigned char*>(longHeader) + 0x6E;
    const auto* const shortEdges =
        static_cast<const unsigned char*>(shortHeader) + 0x6E;
    const std::uint32_t longBandCount = load<std::uint16_t>(longHeader, 0x02);
    const std::uint32_t shortBandCount = load<std::uint16_t>(shortHeader, 0x02);

    std::uint32_t longBandIndex = 0;
    std::uint32_t longMapOffset = 0;
    std::uint32_t longMidpoint =
        (static_cast<std::uint32_t>(load<std::uint16_t>(longEdges, 0)) +
         static_cast<std::uint32_t>(load<std::uint16_t>(longEdges, 2))) >> 1;
    for (std::uint32_t shortBandIndex = 0;
         shortBandIndex < shortBandCount; ++shortBandIndex) {
        const std::uint32_t shortBoundary =
            load<std::uint16_t>(shortEdges,
                               static_cast<std::size_t>(shortBandIndex + 1u) * 2u);
        while (longMidpoint < (shortBoundary << 3) &&
               longBandIndex < longBandCount) {
            store(payload, 0x26B0u + longMapOffset,
                  static_cast<std::uint16_t>(shortBandIndex));
            const std::uint32_t nextLongBandIndex = longBandIndex + 1u;
            longMapOffset = nextLongBandIndex * 2u;
            longMidpoint = (
                static_cast<std::uint32_t>(load<std::uint16_t>(
                    longEdges, static_cast<std::size_t>(longBandIndex + 2u) * 2u)) +
                static_cast<std::uint32_t>(load<std::uint16_t>(
                    longEdges, static_cast<std::size_t>(nextLongBandIndex) * 2u))) >> 1;
            longBandIndex = nextLongBandIndex;
        }
    }
}

bool initializeRefinementPayload(
    void** out, const PsychoacousticElementToolParameters& parameters,
    std::uint32_t channelIndex, bool needsShortBranch,
    const void* configurationSlot, const void* longHeader,
    const void* shortHeader, void** error) noexcept
{
    void* const payload = allocateZeroed(kRefinementPayloadBytes);
    if (payload == nullptr) {
        *error = makeOutOfMemoryError(parameters, kNativeIntensitySource, 0x55A);
        return false;
    }

    auto* const payloadBytes = static_cast<unsigned char*>(payload);
    ::new (payload) float[kSupportedFrameLength];
    ::new (static_cast<void*>(payloadBytes + 0x1000)) float[120];
    ::new (static_cast<void*>(payloadBytes + 0x1790)) float[120];
    ::new (static_cast<void*>(payloadBytes + 0x26b0)) std::uint16_t[kMaximumLongBandCount];
    const void* const auxiliary = load<const void*>(configurationSlot);
    store(payload, 0x1780, load<std::uint64_t>(auxiliary, 0xB0));
    store(payload, 0x2718, static_cast<std::uint32_t>(
        load<std::uint16_t>(longHeader, 0x02)));
    const auto* const edgeBytes = static_cast<const unsigned char*>(longHeader) + 0x6E;
    store(payload, 0x2720, reinterpret_cast<std::uintptr_t>(edgeBytes));
    if (needsShortBranch) {
        const auto* const shortEdgeBytes =
            static_cast<const unsigned char*>(shortHeader) + 0x6E;
        store(payload, 0x1788, load<std::uint64_t>(auxiliary, 0xB8));
        store(payload, 0x2728, static_cast<std::uint32_t>(
            load<std::uint16_t>(shortHeader, 0x02)));
        store(payload, 0x2730, reinterpret_cast<std::uintptr_t>(shortEdgeBytes));
        buildLongToShortBandMap(payload, longHeader, shortHeader);
    }

    const std::size_t clearedBytes =
        static_cast<std::size_t>(parameters.frameLength) * sizeof(std::uint32_t);
    std::memset(payload, 0, clearedBytes);

    for (std::uint32_t group = 0;
         group < kNativeRefinementByteGroupCount; ++group) {
        const std::uint32_t groupBase = 0x1A64u +
            group * kNativeRefinementGroupStride;
        const std::uint32_t byteBase = group * kNativeRefinementGroupEntries;
        for (std::uint32_t index = 0;
             index < kNativeRefinementGroupEntries; ++index) {
            const std::size_t entryOffset =
                static_cast<std::size_t>(index) * sizeof(std::uint32_t);
            store(payload, groupBase - 0xA64u + entryOffset, kNativeFloatOne);
            store(payload, groupBase + entryOffset, kNativeIntMinimum);
            store(payload, 0x19ECu + byteBase + index, std::uint8_t{0});
            store(payload, 0x11E0u + byteBase + index, std::uint8_t{0});
            store(payload, groupBase - 0x738u + entryOffset, std::uint32_t{0});
            store(payload, groupBase - 0x2D4u + entryOffset, std::uint32_t{0});
        }
    }

    for (std::uint32_t index = kNativeRefinementSentinelFirst;
         index <= kNativeRefinementSentinelLast; ++index)
        store(payload, static_cast<std::size_t>(index) * sizeof(std::uint32_t),
              0xFFFFFFFFu);

    std::int32_t rawParameter = 0;
    std::memcpy(&rawParameter, &parameters.rawParameter8, sizeof(rawParameter));
    std::uint32_t scaleWord = kNativeFloatOne;
    if (rawParameter > static_cast<std::int32_t>(kNativeBitrateScaleLimit)) {
        scaleWord = floatBits(divideFloat32(
            floatFromBits(kNativeBitrateScaleWord), static_cast<float>(rawParameter)));
    }
    store(payload, 0x19E8, scaleWord);
    store(payload, 0x1328, std::uint32_t{0});
    store(payload, 0x2A00,
          static_cast<std::uint8_t>(needsShortBranch ? 0 : 1));

    void* const firstSubobject = allocateZeroed(kRefinementSubobjectBytes);
    if (firstSubobject == nullptr) {
        destroyRefinementPayload(payload);
        *error = makeOutOfMemoryError(parameters, kNativeIntensitySource, 0x55A);
        return false;
    }
    store(payload, 0x29F0, firstSubobject);

    void* const secondSubobject = allocateZeroed(kRefinementSubobjectBytes);
    if (secondSubobject == nullptr) {
        destroyRefinementPayload(payload);
        *error = makeOutOfMemoryError(parameters, kNativeIntensitySource, 0x55A);
        return false;
    }
    store(payload, 0x29F8, secondSubobject);
    store(payload, 0x29E8, std::uint32_t{0});

    (void)channelIndex;
    *out = payload;
    return true;
}

bool supportedOuterMode(const std::uint32_t mode) noexcept
{
    return mode == 0x20u || mode == 0x40u || mode == 0x60u;
}

bool highModeSelectionMayNeedSharedConfiguration(
    const PsychoacousticElementToolParameters& parameters) noexcept
{
    return parameters.outerMode > 0x20u && parameters.rawParameter8 > 11999u &&
        parameters.sampleRate > floatFromBits(kNativeStereoGateLowerSampleRate) &&
        parameters.sampleRate < floatFromBits(kNativeStereoGateUpperSampleRate);
}

const char* invalidInput(
    const PsychoacousticElementToolParameters& parameters) noexcept
{
    if (!supportedOuterMode(parameters.outerMode))
        return "unsupported outerMode (requires quality class 0x20, 0x40, or 0x60)";
    if (parameters.frameLength != kSupportedFrameLength)
        return "unsupported frameLength (requires 1024)";
    if (parameters.nativeCore == nullptr || parameters.layout == nullptr)
        return "null native core or element layout";
    if (!supportedSampleRate(parameters.sampleRate))
        return "unsupported sample frequency";

    const auto* const core =
        static_cast<const unsigned char*>(parameters.nativeCore);
    if (load<std::int32_t>(core, 0x04) != kSupportedFrameLength)
        return "native core frame length does not match supported frame";
    const std::uint32_t profileWord = load<std::uint32_t>(core, 0x290);
    if (!supportedNativeProfile(profileWord))
        return "unsupported native profile word (supports 2, 0x17, 0x27)";
    const bool needsShortBranch = !nativeProfileSkipsShortBranch(profileWord);
    const void* const configuration = load<const void*>(core, 0x08);
    if (configuration == nullptr ||
        load<const void*>(configuration, 0x08) == nullptr)
        return "native configuration or auxiliary parameter object is null";

    const BitstreamEncoderLayout& layout = *parameters.layout;
    if (layout.channelCount < 1 || layout.channelCount > 8)
        return "unsupported channelCount (requires 1..8)";
    if (layout.elementCount < 1 || layout.elementCount > layout.channelCount ||
        layout.elements == nullptr)
        return "unsupported element count or table";

    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const BitstreamElementRecord* const source = layout.elements[index];
        if (source == nullptr)
            return "null element record";
        switch (source->type) {
        case 0:
        case 3:
        case 5:
            break;
        case 1: {
            const auto* const bytes =
                reinterpret_cast<const unsigned char*>(source);
            const bool needsSelection = load<std::int32_t>(bytes, 0x24) != 0;
            const bool needsRefinement = load<std::int32_t>(bytes, 0x28) != 0;
            if (!needsSelection && !needsRefinement)
                break;
            const std::int32_t channelIndex = load<std::int32_t>(bytes, 0x08);
            if (channelIndex < 0 || channelIndex >= layout.channelCount)
                return "element channel index is outside the layout";
            const void* configurationSlot = nullptr;
            const void* longHeader = nullptr;
            const void* shortHeader = nullptr;
            if (!validRefinementContext(parameters,
                    static_cast<std::uint32_t>(channelIndex), needsShortBranch,
                    &configurationSlot, &longHeader, &shortHeader))
                return "native side record or long/short SFB plan is invalid";
            break;
        }
        case 2:
            return "element type 2 is not supported by the native constructor";
        default:
            return "unhandled element type";
        }
    }
    return nullptr;
}

}  // namespace

const PsychoacousticElementStaticData*
GetNativePsychoacousticElementStaticData() noexcept
{
    return &kStaticData;
}

void* CreateOwnedPsychoacousticElementTools(
    OwnedPsychoacousticElementTools** out,
    const PsychoacousticElementToolParameters& parameters) noexcept
{
    if (out == nullptr)
        return makeError(parameters, kHostSource, 0, "null output pointer");
    *out = nullptr;

    if (parameters.createError == nullptr || parameters.reportError == nullptr)
        return nullptr;

    if (const char* const invalid = invalidInput(parameters); invalid != nullptr) {
        if (std::strcmp(invalid, "unsupported sample frequency") == 0)
            return makeError(parameters, kNativeToolMainSource, 0x6C,
                             "wrong sample frequency");
        if (std::strcmp(invalid,
                        "element type 2 is not supported by the native constructor") == 0)
            return makeError(parameters, kNativeToolMainSource, 0x9F,
                             "Element not be supported yet");
        if (std::strcmp(invalid, "unhandled element type") == 0)
            return makeError(parameters, kNativeToolMainSource, 0xEF,
                             "unhandled element type");
        return makeError(parameters, kHostSource, 0, invalid);
    }

    auto* const owner = new (std::nothrow) OwnedPsychoacousticElementTools{};
    if (owner == nullptr)
        return makeError(parameters, kNativeToolMainSource, 0x56, "out of memory");

    owner->native = static_cast<PsychoacousticElementToolNativeState*>(
        allocateZeroed(kPsychoacousticElementNativeHeaderBytes));
    if (owner->native == nullptr) {
        delete owner;
        return makeError(parameters, kNativeToolMainSource, 0x56, "out of memory");
    }
    ::new (static_cast<void*>(owner->native)) PsychoacousticElementToolNativeState;

    const BitstreamEncoderLayout& layout = *parameters.layout;
    owner->records = static_cast<unsigned char*>(allocateZeroed(
        static_cast<std::size_t>(layout.channelCount) *
            kPsychoacousticElementNativeRecordBytes));
    if (owner->records == nullptr) {
        destroy(owner);
        return makeError(parameters, kNativeToolMainSource, 0x61, "out of memory");
    }

    owner->native->channelCount = static_cast<std::uint32_t>(layout.channelCount);
    owner->native->elementCount = layout.elementCount;
    owner->native->frameLength = load<std::int32_t>(parameters.nativeCore, 0x04);
    owner->native->elements = owner->records;

    bool sharedConfigurationNeeded = false;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        unsigned char* const row = owner->records +
            static_cast<std::size_t>(index) *
                kPsychoacousticElementNativeRecordBytes;
        const BitstreamElementRecord* const source = layout.elements[index];
        std::memcpy(row, source, kPsychoacousticElementUserRecordBytes);

        if (source->type != 1)
            continue;

        void* error = nullptr;
        if (load<std::int32_t>(source, 0x24) != 0) {
            void* payload = nullptr;
            if (!allocateSelectionPayload(
                    &payload, parameters, &sharedConfigurationNeeded, &error)) {
                destroy(owner);
                return reportNativeError(parameters, 0xB2, error);
            }
            store(row, 0x40, payload);
        }

        if (load<std::int32_t>(source, 0x28) != 0) {
            const std::uint32_t channelIndex = static_cast<std::uint32_t>(
                load<std::int32_t>(source, 0x08));
            const void* configurationSlot = nullptr;
            const void* longHeader = nullptr;
            const void* shortHeader = nullptr;
            const auto* const core =
                static_cast<const unsigned char*>(parameters.nativeCore);
            const bool needsShortBranch = !nativeProfileSkipsShortBranch(
                load<std::uint32_t>(core, 0x290));
            (void)validRefinementContext(parameters, channelIndex,
                                         needsShortBranch, &configurationSlot,
                                         &longHeader, &shortHeader);
            void* payload = nullptr;
            if (!initializeRefinementPayload(
                    &payload, parameters, channelIndex, needsShortBranch,
                    configurationSlot, longHeader, shortHeader, &error)) {
                destroy(owner);
                return reportNativeError(parameters, 0xC9, error);
            }
            store(row, 0x48, payload);
        }
    }

    if (sharedConfigurationNeeded) {
        const auto* const core =
            static_cast<const unsigned char*>(parameters.nativeCore);
        const bool needsShortBranch = !nativeProfileSkipsShortBranch(
            load<std::uint32_t>(core, 0x290));
        if (void* const error = buildSharedPsychoacousticSelectionContext(
                parameters, owner, needsShortBranch)) {
            destroy(owner);
            return reportNativeError(parameters, 0xB2, error);
        }
    }

    *out = owner;
    return nullptr;
}

void* GetOwnedPsychoacousticElementToolsNativeView(
    OwnedPsychoacousticElementTools* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

const void* GetOwnedPsychoacousticElementToolsNativeView(
    const OwnedPsychoacousticElementTools* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

void* GetOwnedPsychoacousticElementToolRecord(
    OwnedPsychoacousticElementTools* owner,
    std::uint32_t elementIndex) noexcept
{
    if (owner == nullptr || owner->native == nullptr ||
        elementIndex >= static_cast<std::uint32_t>(owner->native->elementCount))
        return nullptr;
    return owner->records + static_cast<std::size_t>(elementIndex) *
        kPsychoacousticElementNativeRecordBytes;
}

const void* GetOwnedPsychoacousticElementToolRecord(
    const OwnedPsychoacousticElementTools* owner,
    std::uint32_t elementIndex) noexcept
{
    if (owner == nullptr || owner->native == nullptr ||
        elementIndex >= static_cast<std::uint32_t>(owner->native->elementCount))
        return nullptr;
    return owner->records + static_cast<std::size_t>(elementIndex) *
        kPsychoacousticElementNativeRecordBytes;
}

void DestroyOwnedPsychoacousticElementTools(
    OwnedPsychoacousticElementTools* owner) noexcept
{
    destroy(owner);
}

}  // namespace catb::aac::recovered
