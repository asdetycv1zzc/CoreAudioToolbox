#include "aac_rate_control.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kMaximumQuality = 127;
constexpr float kNativeRateControlDivisor = 1.25F;

bool validMode(const AacBitRateControlMode mode) noexcept
{
    return static_cast<std::uint16_t>(mode) <=
           static_cast<std::uint16_t>(AacBitRateControlMode::Variable);
}

std::uint32_t roundedQuality(const double value) noexcept
{
    if (value >= static_cast<double>(kMaximumQuality) - 0.5)
        return kMaximumQuality;
    return static_cast<std::uint32_t>(value + 0.5);
}

// Default AAC-LC profile rows selected by FUN_1803D42C0(flags=0).
constexpr std::array<AacNativeBitRateProfileRow, 9> kAacLcBitRateProfileRows = {{
    {8000.0,  {8000, 24000, 12000, 16000}},
    {11025.0, {12000, 32000, 16000, 20000}},
    {12000.0, {12000, 32000, 16000, 20000}},
    {16000.0, {12000, 48000, 20000, 24000}},
    {22050.0, {16000, 64000, 24000, 32000}},
    {24000.0, {16000, 64000, 24000, 32000}},
    {32000.0, {24000, 96000, 32000, 48000}},
    {44100.0, {32000, 160000, 48000, 64000}},
    {48000.0, {32000, 160000, 48000, 64000}},
}};
static_assert(sizeof(kAacLcBitRateProfileRows) == 9 * 0x18);

struct AacNativeModeBitRateRow {
    std::uint32_t threshold;
    std::uint32_t lowerCoefficientBits;
    std::uint32_t upperCoefficientBits;
};

constexpr std::array<AacNativeModeBitRateRow, 3> kAacNativeCvbrRows = {{
    {0x00003e80u, 0x3ca3d70au, 0x3e2e147bu},
    {0x0001769cu, 0x3ca3d70au, 0x3e2e147bu},
    {0x00027100u, 0x3ca3d70au, 0x3e75c28fu},
}};
constexpr std::uint32_t kAacNativeCvbrScaleBits = 0x3f3ca1afu;
constexpr std::uint32_t kAacNativeCvbrBaseBits = 0x3f800000u;
static_assert(sizeof(AacNativeModeBitRateRow) == 0x0c);
static_assert(sizeof(float) == sizeof(std::uint32_t));

float floatFromBits(const std::uint32_t bits) noexcept
{
    float value{};
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float addFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs + rhs;
    return result;
}

float multiplyFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs * rhs;
    return result;
}

bool mapNativeModeRate(
    const std::int32_t mode,
    const std::int32_t rate,
    float* const minimum,
    float* const maximum) noexcept
{
    if (minimum == nullptr || maximum == nullptr || rate < 8000 ||
        mode < 0 || mode > 3)
        return false;

    const float rateFloat = static_cast<float>(rate);
    float maximumFloat = rateFloat;
    if (mode == 2) {
        std::size_t row = 0;
        while (row + 1 < kAacNativeCvbrRows.size() &&
               rate > static_cast<std::int32_t>(kAacNativeCvbrRows[row].threshold))
            ++row;

        const float coefficientSum = addFloat32(
            floatFromBits(kAacNativeCvbrRows[row].lowerCoefficientBits),
            floatFromBits(kAacNativeCvbrRows[row].upperCoefficientBits));
        const float scaledCoefficients = multiplyFloat32(
            coefficientSum, floatFromBits(kAacNativeCvbrScaleBits));
        const float cvbrFactor = addFloat32(
            scaledCoefficients, floatFromBits(kAacNativeCvbrBaseBits));
        maximumFloat = multiplyFloat32(cvbrFactor, rateFloat);
    }

    *minimum = rateFloat;
    *maximum = maximumFloat;
    return true;
}

bool effectiveLayoutChannels(
    const std::uint32_t layoutTag,
    std::uint32_t* const channels) noexcept
{
    if (channels == nullptr)
        return false;

    std::uint32_t count = layoutTag & 0xffffu;
    if (layoutTag == 0x007c0006u || layoutTag == 0x007f0008u ||
        layoutTag == 0x008e0007u || layoutTag == 0x00b70008u ||
        layoutTag == 0x00b80008u)
        --count;
    if (count < 1 || count > 2)
        return false;

    *channels = count;
    return true;
}

// Captured tables at 0x180637c28 (rates), 0x180637c80 (quality caps),
// 0x180637bb0 (targets), and 0x18063ac20 (quality matrix).
constexpr std::array<std::int32_t, 12> kTvbrRateBuckets = {
    8000, 11025, 12000, 16000, 22050, 24000,
    32000, 44100, 48000, 64000, 88200, 96000,
};

constexpr std::array<std::int32_t, 15> kTvbrRateCaps = {
    22050, 22050, 32000, 32000, 32000, 32000, 32000, 48000,
    48000, 48000, 48000, 48000, 48000, 48000, 48000,
};

constexpr std::array<std::int32_t, 29> kTvbrPerChannelTargets = {
    6000, 7000, 8000, 9000, 10000, 12000, 14000, 16000, 18000,
    20000, 24000, 28000, 32000, 36000, 40000, 48000, 56000, 64000,
    72000, 80000, 96000, 112000, 128000, 144000, 160000, 192000,
    224000, 256000, 288000,
};

constexpr std::array<std::array<std::uint8_t, 12>, 30> kTvbrQualityMatrix = {{
    {{0x08, 0x05, 0x05, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00}},
    {{0x09, 0x06, 0x06, 0x04, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00}},
    {{0x0a, 0x07, 0x07, 0x05, 0x02, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00}},
    {{0x0b, 0x08, 0x08, 0x06, 0x03, 0x03, 0x01, 0x01, 0x01, 0x01, 0x01, 0x01}},
    {{0x0c, 0x09, 0x09, 0x07, 0x04, 0x04, 0x02, 0x02, 0x02, 0x02, 0x02, 0x02}},
    {{0x0d, 0x0a, 0x0a, 0x08, 0x05, 0x05, 0x03, 0x03, 0x03, 0x03, 0x03, 0x03}},
    {{0x0e, 0x0b, 0x0b, 0x09, 0x06, 0x06, 0x04, 0x04, 0x04, 0x04, 0x04, 0x04}},
    {{0x0f, 0x0c, 0x0c, 0x0a, 0x07, 0x07, 0x05, 0x05, 0x05, 0x05, 0x05, 0x05}},
    {{0x10, 0x0d, 0x0d, 0x0b, 0x08, 0x08, 0x06, 0x06, 0x06, 0x06, 0x06, 0x06}},
    {{0x11, 0x0e, 0x0e, 0x0c, 0x09, 0x09, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07}},
    {{0x12, 0x0f, 0x0f, 0x0d, 0x0a, 0x0a, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08}},
    {{0x13, 0x10, 0x10, 0x0e, 0x0b, 0x0b, 0x09, 0x09, 0x09, 0x09, 0x09, 0x09}},
    {{0x14, 0x11, 0x11, 0x0f, 0x0c, 0x0c, 0x0a, 0x0a, 0x0a, 0x0a, 0x0a, 0x0a}},
    {{0x15, 0x12, 0x12, 0x10, 0x0d, 0x0d, 0x0b, 0x0b, 0x0b, 0x0b, 0x0b, 0x0b}},
    {{0x16, 0x13, 0x13, 0x11, 0x0e, 0x0e, 0x0c, 0x0c, 0x0c, 0x0c, 0x0c, 0x0c}},
    {{0x17, 0x14, 0x14, 0x12, 0x0f, 0x0f, 0x0d, 0x0d, 0x0d, 0x0d, 0x0d, 0x0d}},
    {{0x18, 0x15, 0x15, 0x13, 0x10, 0x10, 0x0e, 0x0e, 0x0e, 0x0e, 0x0e, 0x0e}},
    {{0x19, 0x16, 0x16, 0x14, 0x11, 0x11, 0x0f, 0x0f, 0x0f, 0x0f, 0x0f, 0x0f}},
    {{0x1a, 0x17, 0x17, 0x15, 0x12, 0x12, 0x10, 0x10, 0x10, 0x10, 0x10, 0x10}},
    {{0x1b, 0x18, 0x18, 0x16, 0x13, 0x13, 0x11, 0x11, 0x11, 0x11, 0x11, 0x11}},
    {{0x1b, 0x19, 0x18, 0x17, 0x14, 0x14, 0x12, 0x12, 0x12, 0x12, 0x12, 0x12}},
    {{0x1b, 0x1a, 0x19, 0x18, 0x15, 0x15, 0x13, 0x13, 0x13, 0x13, 0x13, 0x13}},
    {{0x1b, 0x1b, 0x1a, 0x19, 0x16, 0x16, 0x14, 0x14, 0x14, 0x14, 0x14, 0x14}},
    {{0x1b, 0x1b, 0x1b, 0x1a, 0x17, 0x17, 0x15, 0x15, 0x15, 0x15, 0x15, 0x15}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x18, 0x18, 0x16, 0x16, 0x16, 0x16, 0x16, 0x16}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x19, 0x19, 0x17, 0x17, 0x17, 0x17, 0x17, 0x17}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x1a, 0x1a, 0x18, 0x18, 0x18, 0x18, 0x18, 0x18}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x19, 0x19, 0x19, 0x19, 0x19, 0x19}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1a, 0x1a, 0x1a, 0x1a, 0x1a, 0x1a}},
    {{0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b, 0x1b}},
}};

// Default-LC nonnegative-quality branch of 0x1803F15E0. A positive rate
// hint takes the native table-validation branch at 0x1803F1C1F, not the cap.
bool selectDefaultTvbrTarget(
    const std::int32_t sampleRate,
    const std::uint32_t channelCount,
    const std::uint32_t quality,
    const std::int32_t sampleRateHint,
    AacTvbrConfiguration* const out) noexcept
{
    if (out == nullptr || quality > kMaximumQuality ||
        channelCount < 1 || channelCount > 2)
        return false;

    std::uint32_t sampleRateBucket = 0;
    while (sampleRateBucket < kTvbrRateBuckets.size() &&
           kTvbrRateBuckets[sampleRateBucket] != sampleRate)
        ++sampleRateBucket;
    if (sampleRateBucket == kTvbrRateBuckets.size())
        return false;

    constexpr std::uint32_t normalizationBits = 0x41112492U;
    float normalization{};
    std::memcpy(&normalization, &normalizationBits, sizeof(normalization));
    const float normalizedQuality =
        static_cast<float>(quality) / normalization + 0.5F;
    std::uint32_t qualityBin = static_cast<std::uint32_t>(normalizedQuality);
    if (qualityBin > 14)
        qualityBin = 14;

    if (sampleRateHint > 0 &&
        std::find(kTvbrRateBuckets.begin(), kTvbrRateBuckets.end(),
                  sampleRateHint) == kTvbrRateBuckets.end())
        return false;
    const std::int32_t requestedRate = sampleRateHint > 0
        ? sampleRateHint : kTvbrRateCaps[qualityBin];
    const std::int32_t rateCandidate =
        requestedRate < sampleRate ? requestedRate : sampleRate;
    std::uint32_t rateBucket = 0;
    while (rateBucket < kTvbrRateBuckets.size() &&
           kTvbrRateBuckets[rateBucket] < rateCandidate)
        ++rateBucket;
    if (rateBucket == kTvbrRateBuckets.size() ||
        kTvbrRateBuckets[rateBucket] != rateCandidate)
        return false;

    std::size_t targetIndex = 2;
    for (; targetIndex < 28; ++targetIndex) {
        const int threshold =
            static_cast<int>(kTvbrQualityMatrix[targetIndex][rateBucket]) - 8;
        if (static_cast<int>(qualityBin) <= threshold)
            break;
    }

    const int selectedQualityBin =
        static_cast<int>(kTvbrQualityMatrix[targetIndex][rateBucket]) - 8;
    if (selectedQualityBin < 0)
        return false;
    const float scaledQuality =
        static_cast<float>(selectedQualityBin) * normalization;
    const float adjustedQualityValue = scaledQuality + 0.5F;
    const auto adjustedQuality =
        static_cast<std::uint16_t>(adjustedQualityValue);
    const std::int64_t totalTarget =
        static_cast<std::int64_t>(kTvbrPerChannelTargets[targetIndex]) *
        channelCount;
    if (totalTarget <= 0 ||
        totalTarget > std::numeric_limits<std::int32_t>::max())
        return false;

    *out = {rateCandidate, static_cast<std::int32_t>(totalTarget),
            static_cast<std::uint32_t>(kTvbrPerChannelTargets[targetIndex]),
            adjustedQuality};
    return true;
}

}  // namespace

bool BuildAacLcNativeBitRateCandidates(
    const AacNativeBitRateProfileRow* const profileRows,
    const std::size_t profileRowCount,
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    std::vector<std::uint32_t>* const out) noexcept
{
    if (out == nullptr || profileRows == nullptr || profileRowCount == 0 ||
        supportedLayoutTags == nullptr || supportedLayoutTagCount == 0)
        return false;

    try {
        std::vector<std::uint32_t> candidates;
        if (profileRowCount > candidates.max_size() / 4 / supportedLayoutTagCount)
            return false;
        candidates.reserve(profileRowCount * supportedLayoutTagCount * 4);
        for (std::size_t layoutIndex = 0; layoutIndex < supportedLayoutTagCount;
             ++layoutIndex) {
            const std::uint32_t tag = supportedLayoutTags[layoutIndex];
            std::uint32_t channels = tag & 0xffffu;
            if (tag == 0x007c0006u || tag == 0x007f0008u ||
                tag == 0x008e0007u || tag == 0x00b70008u || tag == 0x00b80008u)
                --channels;
            if (channels == 0)
                return false;
            for (std::size_t row = 0; row < profileRowCount; ++row) {
                for (const std::uint32_t word : profileRows[row].candidateWords)
                    candidates.push_back(word * channels);
            }
        }

        // 0x1803CD650 with its third argument zero orders unsigned keys and
        // rejects equal keys. This host vector is not a native container ABI.
        std::sort(candidates.begin(), candidates.end());
        candidates.erase(std::unique(candidates.begin(), candidates.end()),
                         candidates.end());
        const std::size_t originalSize = candidates.size();
        std::size_t current = 0;
        std::size_t retained = 1;
        std::uint32_t previousGap = 0;
        while (current + 1 < originalSize) {
            std::size_t next = current + 1;
            while (next < originalSize &&
                   candidates[next] - candidates[current] < previousGap)
                ++next;
            if (next == originalSize)
                return false;
            previousGap = candidates[next] - candidates[current];
            candidates[retained++] = candidates[next];
            current = next;
        }
        candidates.resize(retained);

        // The LC override tests only iterator != end, not equality. Preserve
        // its conditional insertion, including a duplicate if already present.
        const auto position = std::lower_bound(candidates.begin(), candidates.end(),
                                               std::uint32_t{28000});
        if (position != candidates.end())
            candidates.insert(position, std::uint32_t{28000});
        out->swap(candidates);
        return true;
    } catch (...) {
        return false;
    }
}

bool BuildCapturedAacLcNativeBitRateCandidates(
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    std::vector<std::uint32_t>* const out) noexcept
{
    return BuildAacLcNativeBitRateCandidates(
        kAacLcBitRateProfileRows.data(), kAacLcBitRateProfileRows.size(),
        supportedLayoutTags, supportedLayoutTagCount, out);
}

bool QueryAacLcNativeBitRateBounds(
    const AacLcNativeBitRateBoundsRow* const rows,
    const std::size_t rowCount,
    const double sampleRate,
    const std::uint32_t layoutTag,
    const AacLcNativeBitRateBoundsOverrides& overrides,
    AacBitRateValueRange* const out) noexcept
{
    if (out == nullptr || (rowCount != 0 && rows == nullptr))
        return false;

    std::uint32_t channelMultiplier = layoutTag & 0xffffu;
    if (layoutTag == 0x007c0006u || layoutTag == 0x007f0008u ||
        layoutTag == 0x008e0007u || layoutTag == 0x00b70008u ||
        layoutTag == 0x00b80008u)
        --channelMultiplier;

    AacBitRateValueRange range{0.0, 0.0};
    bool found = false;
    for (std::size_t row = 0; row < rowCount; ++row) {
        if (rows[row].sampleRateKey != sampleRate)
            continue;

        const std::uint32_t minimum =
            rows[row].lowerValue * channelMultiplier;
        const std::uint32_t maximum =
            rows[row].upperValue * channelMultiplier;
        range.minimum = static_cast<double>(minimum);
        range.maximum = static_cast<double>(maximum);
        found = true;
        break;
    }
    if (!found) {
        *out = range;
        return true;
    }

    const std::uint32_t selectorMask =
        (overrides.selector28 - 0x17u) & 0xffffffefu;
    if (selectorMask != 0 && overrides.flags20 == 0 &&
        overrides.flags24 == 0) {
        if (channelMultiplier == 1) {
            if (sampleRate == overrides.monoMaximumRateKey0 ||
                sampleRate == overrides.monoMaximumRateKey1) {
                range.maximum = 256000.0;
                *out = range;
                return true;
            }
            if (sampleRate == overrides.minimumRateKey)
                range.minimum = 8000.0;
        } else if (channelMultiplier == 2 &&
                   sampleRate == overrides.minimumRateKey) {
            range.minimum = 16000.0;
        }
    }

    *out = range;
    return true;
}

bool QueryCapturedAacLcNativeBitRateBounds(
    const double sampleRate,
    const std::uint32_t layoutTag,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    AacBitRateValueRange* const out) noexcept
{
    std::array<AacLcNativeBitRateBoundsRow,
               kAacLcBitRateProfileRows.size()> rows{};
    for (std::size_t index = 0; index < rows.size(); ++index) {
        const auto& profile = kAacLcBitRateProfileRows[index];
        rows[index] = {profile.sampleRate, profile.candidateWords[0],
                       profile.candidateWords[1], 0, 0};
    }

    const AacLcNativeBitRateBoundsOverrides overrides{
        2, 0, 0, specialRateKeys.monoMaximumRateKey0,
        specialRateKeys.monoMaximumRateKey1,
        specialRateKeys.minimumRateKey};
    return QueryAacLcNativeBitRateBounds(
        rows.data(), rows.size(), sampleRate, layoutTag, overrides, out);
}

bool QueryCapturedAacLcNativeBitRateBounds(
    const double sampleRate,
    const std::uint32_t layoutTag,
    AacBitRateValueRange* const out) noexcept
{
    return QueryCapturedAacLcNativeBitRateBounds(
        sampleRate, layoutTag, kCapturedAacLcNativeBitRateSpecialRateKeys, out);
}

bool FilterAacLcNativeBitRateCandidates(
    const std::uint32_t* const ascendingCandidates,
    const std::size_t candidateCount,
    const AacBitRateValueRange& bounds,
    std::vector<std::uint32_t>* const out) noexcept
{
    if (out == nullptr || (candidateCount != 0 && ascendingCandidates == nullptr) ||
        !std::isfinite(bounds.minimum) || !std::isfinite(bounds.maximum))
        return false;

    try {
        std::vector<std::uint32_t> filtered;
        filtered.reserve(candidateCount);
        for (std::size_t index = 0; index < candidateCount; ++index) {
            const double candidate =
                static_cast<double>(ascendingCandidates[index]);
            if (candidate < bounds.minimum)
                continue;
            if (candidate > bounds.maximum)
                break;
            filtered.push_back(ascendingCandidates[index]);
        }
        out->swap(filtered);
        return true;
    } catch (...) {
        return false;
    }
}

bool BuildCapturedAacLcNativeBitRateCandidatesInBounds(
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    const double sampleRate,
    const std::uint32_t layoutTag,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    std::vector<std::uint32_t>* const out) noexcept
{
    if (out == nullptr)
        return false;

    std::vector<std::uint32_t> candidates;
    if (!BuildCapturedAacLcNativeBitRateCandidates(
            supportedLayoutTags, supportedLayoutTagCount, &candidates))
        return false;

    AacBitRateValueRange bounds{};
    if (!QueryCapturedAacLcNativeBitRateBounds(
            sampleRate, layoutTag, specialRateKeys, &bounds))
        return false;
    return FilterAacLcNativeBitRateCandidates(
        candidates.data(), candidates.size(), bounds, out);
}

bool BuildCapturedAacLcNativeBitRateCandidatesInBounds(
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    const double sampleRate,
    const std::uint32_t layoutTag,
    std::vector<std::uint32_t>* const out) noexcept
{
    return BuildCapturedAacLcNativeBitRateCandidatesInBounds(
        supportedLayoutTags, supportedLayoutTagCount, sampleRate, layoutTag,
        kCapturedAacLcNativeBitRateSpecialRateKeys, out);
}

bool MapAacLcNativeBitRateCandidateByMode(
    const AacBitRateControlMode mode,
    const std::uint32_t candidateBitRate,
    const std::uint32_t layoutTag,
    AacBitRateValueRange* const out) noexcept
{
    if (out == nullptr || !validMode(mode))
        return false;

    std::uint32_t channels = 0;
    if (!effectiveLayoutChannels(layoutTag, &channels))
        return false;

    const std::uint32_t perChannelRate = candidateBitRate / channels;
    std::int32_t nativeRate = 0;
    std::memcpy(&nativeRate, &perChannelRate, sizeof(nativeRate));

    float nativeMinimum = 0.0F;
    float nativeMaximum = 0.0F;
    if (!mapNativeModeRate(static_cast<std::int32_t>(mode), nativeRate,
                           &nativeMinimum, &nativeMaximum))
        return false;

    const float channelScale = static_cast<float>(channels);
    AacBitRateValueRange range{};
    range.minimum = static_cast<double>(multiplyFloat32(channelScale, nativeMinimum));
    range.maximum = static_cast<double>(multiplyFloat32(channelScale, nativeMaximum));
    *out = range;
    return true;
}

bool BuildCapturedAacLcNativeBitRateRanges(
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    const double sampleRate,
    const std::uint32_t layoutTag,
    const AacBitRateControlMode mode,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    std::vector<AacBitRateValueRange>* const out) noexcept
{
    if (out == nullptr || !validMode(mode))
        return false;

    std::vector<std::uint32_t> candidates;
    if (!BuildCapturedAacLcNativeBitRateCandidatesInBounds(
            supportedLayoutTags, supportedLayoutTagCount, sampleRate,
            layoutTag, specialRateKeys, &candidates))
        return false;

    try {
        std::vector<AacBitRateValueRange> ranges;
        ranges.reserve(candidates.size());
        for (const std::uint32_t candidate : candidates) {
            AacBitRateValueRange range{};
            if (!MapAacLcNativeBitRateCandidateByMode(
                    mode, candidate, layoutTag, &range))
                return false;
            ranges.push_back(range);
        }
        out->swap(ranges);
        return true;
    } catch (...) {
        return false;
    }
}

bool BuildCapturedAacLcNativeBitRateRanges(
    const std::uint32_t* const supportedLayoutTags,
    const std::size_t supportedLayoutTagCount,
    const double sampleRate,
    const std::uint32_t layoutTag,
    const AacBitRateControlMode mode,
    std::vector<AacBitRateValueRange>* const out) noexcept
{
    return BuildCapturedAacLcNativeBitRateRanges(
        supportedLayoutTags, supportedLayoutTagCount, sampleRate, layoutTag,
        mode, kCapturedAacLcNativeBitRateSpecialRateKeys, out);
}

bool BuildCapturedAacLcNativeBitRateRanges(
    const double sampleRate,
    const std::uint32_t channelCount,
    const AacBitRateControlMode mode,
    std::vector<AacBitRateValueRange>* const out) noexcept
{
    if (channelCount < 1 || channelCount > 2)
        return false;

    // The native range builder uses the full AAC-LC layout list even when the
    // selected encoder layout is mono or stereo.
    constexpr std::array<std::uint32_t, 12> layoutTags = {
        0x00640001u, 0x00650002u, 0x00720003u, 0x006c0004u,
        0x00740004u, 0x00780005u, 0x007c0006u, 0x008d0006u,
        0x008e0007u, 0x008f0007u, 0x007f0008u, 0x00900008u};
    const std::uint32_t layoutTag = channelCount == 1
        ? kAacLcMonoLayoutTag : kAacLcStereoLayoutTag;
    return BuildCapturedAacLcNativeBitRateRanges(
        layoutTags.data(), layoutTags.size(), sampleRate, layoutTag, mode, out);
}

bool ResolveAacDefaultTvbrConfiguration(
    const AacRateControlSettings& settings,
    const std::int32_t sourceSampleRate,
    const std::uint32_t channelCount,
    AacTvbrConfiguration* const out) noexcept
{
    return ResolveAacDefaultTvbrConfiguration(
        settings, sourceSampleRate, channelCount, 0, out);
}

bool ResolveAacDefaultTvbrConfiguration(
    const AacRateControlSettings& settings,
    const std::int32_t sourceSampleRate,
    const std::uint32_t channelCount,
    const std::int32_t sampleRateHint,
    AacTvbrConfiguration* const out) noexcept
{
    const auto expectedQualityClass = settings.codecQuality < 48
        ? 0x20u : (settings.codecQuality < 80 ? 0x40u : 0x60u);
    if (settings.mode != AacBitRateControlMode::Variable ||
        settings.codecQuality > kMaximumQuality ||
        settings.nativeQualityClass != expectedQualityClass ||
        !settings.hasVbrQuality || settings.hasEncodeBitRate)
        return false;
    return selectDefaultTvbrTarget(sourceSampleRate, channelCount,
                                   settings.vbrQuality, sampleRateHint, out);
}

std::int64_t ComputeAacNativeRateControlValue(
    const std::uint32_t paklValue,
    const std::uint32_t pakfValue,
    const float rateValue) noexcept
{
    if (paklValue == 0)
        return 0;

    const float numerator = static_cast<float>(paklValue) * rateValue;
    const float denominator =
        static_cast<float>(pakfValue) * kNativeRateControlDivisor;
    const float converted = numerator / denominator;
    if (!std::isfinite(converted))
        return std::numeric_limits<std::int64_t>::min();

    const double wide = static_cast<double>(converted);
    const double lowerBound =
        static_cast<double>(std::numeric_limits<std::int64_t>::min());
    const double upperBound = -lowerBound;
    if (wide < lowerBound || wide >= upperBound)
        return std::numeric_limits<std::int64_t>::min();
    return static_cast<std::int64_t>(converted);
}

bool IsAacNativeRateControlValueAtLeast(
    const std::uint32_t paklValue,
    const std::uint32_t pakfValue,
    const float rateValue,
    const std::uint32_t minimum) noexcept
{
    const auto converted = ComputeAacNativeRateControlValue(
        paklValue, pakfValue, rateValue);
    return static_cast<std::uint32_t>(converted) >= minimum;
}

bool ResolveAacRateControlSettings(
    const AacRateControlRequest& request,
    AacRateControlSettings* const out) noexcept
{
    if (out == nullptr || !validMode(request.mode) ||
        request.channelCount < 1 || request.channelCount > 2 ||
        !std::isfinite(request.value) || request.value < 0.0 ||
        (request.availableBitRateCount != 0 &&
         request.availableBitRates == nullptr))
        return false;

    AacRateControlSettings settings{};
    settings.mode = request.mode;
    settings.codecQuality = request.codecQuality < kMaximumQuality
        ? request.codecQuality : kMaximumQuality;
    settings.nativeQualityClass = settings.codecQuality < 48
        ? 0x20u : (settings.codecQuality < 80 ? 0x40u : 0x60u);

    if (request.mode == AacBitRateControlMode::Variable) {
        settings.hasVbrQuality = true;
        settings.vbrQuality = roundedQuality(request.value);
        *out = settings;
        return true;
    }

    const bool selectHighestAvailable = request.value == 0.0;
    double target = request.value;
    if (!selectHighestAvailable) {
        if (target >= 8000.0) {
            // Already in bits per second.
        } else if (target >= 8.0) {
            target *= 1000.0;
        } else {
            if (!std::isfinite(request.sampleRate) || request.sampleRate <= 0.0)
                return false;
            target *= static_cast<double>(request.channelCount) * request.sampleRate;
        }

        if (!std::isfinite(target))
            return false;
    }

    double distance = std::numeric_limits<double>::max();
    bool hasCandidate = false;
    for (std::size_t index = 0; index < request.availableBitRateCount; ++index) {
        const double candidate = request.availableBitRates[index];
        if (!std::isfinite(candidate) || candidate <= 0.0)
            continue;
        if (selectHighestAvailable) {
            if (!hasCandidate || candidate > settings.encodeBitRate) {
                settings.encodeBitRate = candidate;
                hasCandidate = true;
            }
        } else {
            const double difference = std::abs(target - candidate);
            if (!hasCandidate || difference < distance) {
                distance = difference;
                settings.encodeBitRate = candidate;
                hasCandidate = true;
            }
        }
    }
    settings.hasEncodeBitRate = true;
    *out = settings;
    return true;
}

bool ResolveQaacRateControlSettings(
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    const double sampleRate,
    const std::uint32_t channelCount,
    const double* const availableBitRates,
    const std::size_t availableBitRateCount,
    AacRateControlSettings* const out) noexcept
{
    if (codecQualityOption > 2)
        return false;
    const AacRateControlRequest request = {
        mode, value, (codecQualityOption + 1U) << 5U,
        sampleRate, channelCount, availableBitRates, availableBitRateCount};
    return ResolveAacRateControlSettings(request, out);
}

bool ResolveCapturedQaacRateControlSettings(
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    const double sampleRate,
    const std::uint32_t channelCount,
    AacRateControlSettings* const out) noexcept
{
    if (out == nullptr)
        return false;

    if (mode == AacBitRateControlMode::Variable) {
        return ResolveQaacRateControlSettings(
            mode, value, codecQualityOption, sampleRate, channelCount,
            nullptr, 0, out);
    }

    std::vector<AacBitRateValueRange> ranges;
    if (!BuildCapturedAacLcNativeBitRateRanges(
            sampleRate, channelCount, mode, &ranges))
        return false;

    try {
        std::vector<double> availableBitRates;
        availableBitRates.reserve(ranges.size());
        for (const auto& range : ranges)
            availableBitRates.push_back(range.minimum);
        return ResolveQaacRateControlSettings(
            mode, value, codecQualityOption, sampleRate, channelCount,
            availableBitRates.data(), availableBitRates.size(), out);
    } catch (...) {
        return false;
    }
}

bool ResolveQaacDefaultAacLcRateControlSettings(
    AacRateControlSettings* const out) noexcept
{
    return ResolveQaacRateControlSettings(
        AacBitRateControlMode::Variable, kQaacDefaultAacLcTvbrQuality,
        kQaacDefaultCodecQualityOption, 0.0, 1, nullptr, 0, out);
}

bool ApplyAacRateControlSettingsToEncoderState(
    const AacRateControlSettings& settings,
    AacEncoderStateParameters* const parameters) noexcept
{
    const auto channelCount = parameters == nullptr
        ? 0u : parameters->psychoacoustics.channelCount;
    const auto expectedQualityClass = settings.codecQuality < 48
        ? 0x20u : (settings.codecQuality < 80 ? 0x40u : 0x60u);
    if (parameters == nullptr || !validMode(settings.mode) ||
        settings.codecQuality > kMaximumQuality ||
        settings.nativeQualityClass != expectedQualityClass ||
        channelCount < 1 || channelCount > 2)
        return false;

    if (settings.mode == AacBitRateControlMode::Variable) {
        if (!settings.hasVbrQuality ||
            settings.vbrQuality > kMaximumQuality || settings.hasEncodeBitRate ||
            parameters->bitstream.frameLength != 1024 ||
            parameters->psychoacoustics.frameLength != 1024 ||
            parameters->psychoacoustics.sampleRate !=
                static_cast<float>(parameters->bitstream.sampleRate))
            return false;

        AacTvbrConfiguration selection{};
        if (!ResolveAacDefaultTvbrConfiguration(
                settings, parameters->bitstream.sampleRate, channelCount,
                parameters->tvbrSampleRateHint, &selection) ||
            selection.sampleRate != parameters->bitstream.sampleRate ||
            !ApplyAacBitRateControlMode(
                *parameters, AacBitRateControlMode::Variable))
            return false;

        parameters->psychoacoustics.rawArgument9 =
            settings.nativeQualityClass;
        parameters->bitstream.field0DCValue = selection.targetBitsPerSecond;
        parameters->psychoacoustics.rawArgument4 =
            static_cast<std::uint32_t>(selection.targetBitsPerSecond) /
            channelCount;
        parameters->outerWord114 = selection.adjustedQuality;
        return true;
    }

    if (!settings.hasEncodeBitRate || !std::isfinite(settings.encodeBitRate) ||
        settings.encodeBitRate <= 0.0 ||
        settings.encodeBitRate >
            static_cast<double>(std::numeric_limits<std::int32_t>::max()) ||
        settings.hasVbrQuality)
        return false;

    const auto frameBudgetTarget =
        static_cast<std::int32_t>(settings.encodeBitRate);
    if (frameBudgetTarget <= 0)
        return false;
    if (!ApplyAacBitRateControlMode(*parameters, settings.mode))
        return false;
    parameters->psychoacoustics.rawArgument9 = settings.nativeQualityClass;
    parameters->bitstream.field0DCValue = frameBudgetTarget;
    parameters->psychoacoustics.rawArgument4 =
        static_cast<std::uint32_t>(frameBudgetTarget) / channelCount;
    return true;
}

bool ApplyCapturedQaacRateControlSettingsToEncoderState(
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    AacEncoderStateParameters* const parameters) noexcept
{
    if (parameters == nullptr)
        return false;

    AacRateControlSettings settings{};
    if (!ResolveCapturedQaacRateControlSettings(
            mode, value, codecQualityOption,
            static_cast<double>(parameters->bitstream.sampleRate),
            parameters->psychoacoustics.channelCount, &settings))
        return false;
    return ApplyAacRateControlSettingsToEncoderState(settings, parameters);
}

bool ApplyAacRateControlSettingsToEncoderState(
    const AacRateControlSettings& settings,
    const std::int32_t frameBudgetTargetBitsPerSecond,
    AacEncoderStateParameters* const parameters) noexcept
{
    if (parameters == nullptr || frameBudgetTargetBitsPerSecond <= 0 ||
        settings.mode == AacBitRateControlMode::Variable)
        return false;
    const auto channelCount = parameters->psychoacoustics.channelCount;
    if (channelCount < 1 || channelCount > 2)
        return false;
    if (!ApplyAacRateControlSettingsToEncoderState(settings, parameters))
        return false;

    parameters->psychoacoustics.rawArgument4 =
        static_cast<std::uint32_t>(frameBudgetTargetBitsPerSecond) /
        channelCount;
    parameters->bitstream.field0DCValue = frameBudgetTargetBitsPerSecond;
    return true;
}

}  // namespace catb::aac::recovered
