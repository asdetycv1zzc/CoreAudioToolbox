#include "psychoacoustic_native_data.h"

#include "psychoacoustic_model.h"
#include "detail/psychoacoustic_table_capture.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kTuningChoiceCount = 7;
constexpr std::size_t kTuningRecordCount = 28;
constexpr std::size_t kClassMapRowCount = 30;
constexpr std::size_t kClassMapColumnCount = 12;
constexpr std::size_t kCoefficientRowCount = 28;
constexpr std::size_t kSfbRateCount = 12;
constexpr std::size_t kSfbHeaderCount = 24;
constexpr std::size_t kAuxiliaryThresholdCount = 8;
constexpr std::size_t kAuxiliaryRateRowCount = 24;
constexpr std::size_t kAuxiliaryScaleRowCount = 24;
constexpr std::size_t kNativeFloatWordCount = 93;
constexpr std::size_t kSfbEdgesOffset = 0x6e;

template <std::size_t Capacity>
struct ParsedWords {
    std::array<std::uint32_t, Capacity> words{};
    std::size_t count = 0;
    bool valid = false;
};

template <std::size_t Capacity>
struct ParsedCapture {
    std::array<std::uint8_t, Capacity> bytes{};
    std::size_t size = 0;
    bool valid = false;
};

constexpr int hexDigit(char value) noexcept
{
    if (value >= '0' && value <= '9')
        return value - '0';
    if (value >= 'a' && value <= 'f')
        return value - 'a' + 10;
    if (value >= 'A' && value <= 'F')
        return value - 'A' + 10;
    return -1;
}

template <std::size_t Capacity, std::size_t TextSize>
constexpr ParsedCapture<Capacity> parseCapturedBytes(
    const char (&text)[TextSize]) noexcept
{
    constexpr char prefix[] = "bytes               : ";
    constexpr std::size_t prefixSize = sizeof(prefix) - 1;
    ParsedCapture<Capacity> result{};
    std::size_t lineStart = 0;
    bool found = false;
    while (lineStart + prefixSize <= TextSize - 1) {
        bool matches = true;
        for (std::size_t i = 0; i < prefixSize; ++i) {
            if (text[lineStart + i] != prefix[i]) {
                matches = false;
                break;
            }
        }
        if (matches) {
            found = true;
            std::size_t cursor = lineStart + prefixSize;
            while (cursor < TextSize - 1 && text[cursor] != '\n' && text[cursor] != '\r') {
                if (text[cursor] == ' ') {
                    ++cursor;
                    continue;
                }
                if (cursor + 1 >= TextSize - 1 || result.size == Capacity)
                    return result;
                const int high = hexDigit(text[cursor]);
                const int low = hexDigit(text[cursor + 1]);
                if (high < 0 || low < 0)
                    return result;
                result.bytes[result.size++] = static_cast<std::uint8_t>((high << 4) | low);
                cursor += 2;
                if (cursor < TextSize - 1 && text[cursor] != ' ' &&
                    text[cursor] != '\n' && text[cursor] != '\r')
                    return result;
            }
            break;
        }
        while (lineStart < TextSize - 1 && text[lineStart] != '\n')
            ++lineStart;
        if (lineStart < TextSize - 1)
            ++lineStart;
    }
    result.valid = found && result.size != 0;
    return result;
}

template <std::size_t Capacity, std::uint64_t ExpectedAddress, std::size_t TextSize>
constexpr ParsedWords<Capacity> parseCapturedDwords(
    const char (&text)[TextSize]) noexcept
{
    constexpr char prefix[] = "dwords              : ";
    constexpr std::size_t prefixSize = sizeof(prefix) - 1;
    ParsedWords<Capacity> result{};
    std::size_t lineStart = 0;
    bool found = false;
    while (lineStart + prefixSize <= TextSize - 1) {
        bool matches = true;
        for (std::size_t i = 0; i < prefixSize; ++i) {
            if (text[lineStart + i] != prefix[i]) {
                matches = false;
                break;
            }
        }
        if (matches) {
            found = true;
            std::size_t cursor = lineStart + prefixSize;
            std::uint64_t rowAddress = 0;
            std::size_t addressDigits = 0;
            while (cursor < TextSize - 1 && text[cursor] != ' ' &&
                   text[cursor] != '\n' && text[cursor] != '\r') {
                const int digit = hexDigit(text[cursor]);
                if (digit < 0 || addressDigits == 16)
                    return result;
                rowAddress = (rowAddress << 4) | static_cast<std::uint64_t>(digit);
                ++addressDigits;
                ++cursor;
            }
            if (addressDigits == 0 || rowAddress != ExpectedAddress + result.count * 4)
                return result;
            while (cursor < TextSize - 1 && text[cursor] == ' ')
                ++cursor;
            while (cursor < TextSize - 1 && text[cursor] != '\n' && text[cursor] != '\r') {
                if (text[cursor] == ' ') {
                    ++cursor;
                    continue;
                }
                if (cursor + 8 > TextSize - 1 || result.count == Capacity)
                    return result;
                std::uint32_t value = 0;
                for (std::size_t digitIndex = 0; digitIndex < 8; ++digitIndex) {
                    const int digit = hexDigit(text[cursor + digitIndex]);
                    if (digit < 0)
                        return result;
                    value = (value << 4) | static_cast<std::uint32_t>(digit);
                }
                result.words[result.count++] = value;
                cursor += 8;
                if (cursor < TextSize - 1 && text[cursor] != ' ' &&
                    text[cursor] != '\n' && text[cursor] != '\r')
                    return result;
            }
            while (lineStart < TextSize - 1 && text[lineStart] != '\n')
                ++lineStart;
            if (lineStart < TextSize - 1)
                ++lineStart;
            continue;
        }
        while (lineStart < TextSize - 1 && text[lineStart] != '\n')
            ++lineStart;
        if (lineStart < TextSize - 1)
            ++lineStart;
    }
    result.valid = found && result.count != 0;
    return result;
}

constexpr std::uint16_t readLittleEndian16(
    const std::uint8_t* bytes) noexcept
{
    return static_cast<std::uint16_t>(bytes[0]) |
        static_cast<std::uint16_t>(static_cast<std::uint16_t>(bytes[1]) << 8);
}

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    static_assert(sizeof(value) == sizeof(bits));
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double doubleFromBits(std::uint64_t bits) noexcept
{
    double value;
    static_assert(sizeof(value) == sizeof(bits));
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

constexpr std::uint32_t kNativeScalarWordBits[kNativeFloatWordCount] = {
    0x3b8f3238u, 0x3dcccccd, 0x3e4ccccdu, 0x3ea8f5c3u,
    0x3f19999au, 0x3f266666u, 0x3f4ccccdu, 0x40000000u,
    0x3f947ae1u, 0x3f99999au, 0x3fa80000u, 0x3ff33333u,
    0x00000000u, 0x00000000u, 0x40080000u, 0x00000000u,
    0x40140000u, 0x4019999au, 0x40200000u, 0x4039999au,
    0x40400000u, 0x40533333u, 0x40600000u, 0x40733333u,
    0x00000000u, 0x00000000u, 0x40790000u, 0x40800000u,
    0x40a00000u, 0x40b00000u, 0x41000000u, 0x41112492u,
    0x41300000u, 0x41380000u, 0x41400000u, 0x41600000u,
    0x41a00000u, 0x41ab3333u, 0x41b00000u, 0x41c5999au,
    0x41f00000u, 0x42480000u, 0x428c0000u, 0x42c80000u,
    0x43480000u, 0x437a0000u, 0x43fa0000u, 0x457a0000u,
    0x459c4000u, 0x45f9fc00u, 0x45fa0400u, 0x4679d800u,
    0x467a0000u, 0x467a0200u, 0x467a0400u, 0x468ca000u,
    0x469c4000u, 0x46abe000u, 0x46bb6c00u, 0x46bb8000u,
    0x46bb8100u, 0x46bb8200u, 0x46dac000u, 0x46f9ec00u,
    0x46fa0100u, 0x470ca000u, 0x471c4000u, 0x472be000u,
    0x472c4400u, 0x473b8000u, 0x473b8080u, 0x47435000u,
    0x47473800u, 0x475ac000u, 0x477a0000u, 0x477a0080u,
    0x47bb8040u, 0xbdcccccd, 0xbecccccd, 0xbf000000u,
    0xbf666666u, 0xbf8ccccdu, 0xbf99999au, 0xbfc00000u,
    0xbfd9999au, 0xc0400000u, 0xc0733333u, 0xc0966666u,
    0xc0a9999au, 0xc0c00000u, 0xc0c9999au, 0xc1200000u,
    0xc2c00000u,
};
static_assert(sizeof(kNativeScalarWordBits) / sizeof(kNativeScalarWordBits[0]) ==
              kNativeFloatWordCount);

constexpr std::uint32_t kFrequencyClassBoundaryWords[] = {
    0x0004e200u, 0x00001f40u, 0x00002b11u, 0x00002ee0u,
    0x00003e80u, 0x00005622u, 0x00005dc0u, 0x00007d00u,
    0x0000ac44u, 0x0000bb80u, 0x0000fa00u, 0x00015888u,
    0x00017700u,
};
constexpr std::int8_t kClassBiasBytes[] = {
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
};
constexpr std::uint32_t kTuningCurveKnotWords[] = {
    0x00000000u, 0x43fa0000u, 0x447a0000u, 0x44fa0000u,
    0x459c4000u, 0x461c4000u, 0x469c4000u, 0x49742400u,
};
constexpr std::uint32_t kVectorValueWords[] = {
    0x00000000u, 0x00000001u, 0x00000002u, 0x00000003u,
};
constexpr std::uint32_t kSfbSampleRateBits[kSfbRateCount] = {
    0x45fa0000u, 0x462c4400u, 0x463b8000u, 0x467a0000u,
    0x46ac4400u, 0x46bb8000u, 0x46fa0000u, 0x472c4400u,
    0x473b8000u, 0x477a0000u, 0x47ac4400u, 0x47bb8000u,
};

constexpr auto kTuningChoiceHeader =
    parseCapturedDwords<28, 0x1807f8950ULL>(capture::kPamTuningChoiceHeaderLog);
constexpr auto kScaleChoiceCapture =
    parseCapturedDwords<28, 0x1807f89c0ULL>(capture::kPamScaleChoiceLog);
constexpr auto kClassMapCapture =
    parseCapturedDwords<90, 0x18063ac20ULL>(capture::kPamClassMapLog);
constexpr auto kRawCoefficientCapture =
    parseCapturedDwords<168, 0x180637dd0ULL>(capture::kPamRawCoefficientRowsLog);
constexpr auto kModeCoefficientCapture =
    parseCapturedDwords<168, 0x180637910ULL>(capture::kPamModeCoefficientRowsLog);
constexpr auto kClassCurveCapture =
    parseCapturedDwords<196, 0x18063778cULL>(capture::kPamClassCurveRowsLog);
constexpr auto kAuxiliaryCapture =
    parseCapturedDwords<248, 0x1806414b0ULL>(capture::kPamAuxiliaryTablesLog);
constexpr std::array<ParsedWords<392>, kTuningChoiceCount> kTuningCaptures = {{
    parseCapturedDwords<392, 0x1806380a0ULL>(capture::kPamTuningRecords00Log),
    parseCapturedDwords<392, 0x1806386c0ULL>(capture::kPamTuningRecords01Log),
    parseCapturedDwords<392, 0x180638ce0ULL>(capture::kPamTuningRecords02Log),
    parseCapturedDwords<392, 0x180639300ULL>(capture::kPamTuningRecords03Log),
    parseCapturedDwords<392, 0x180639920ULL>(capture::kPamTuningRecords04Log),
    parseCapturedDwords<392, 0x180639f40ULL>(capture::kPamTuningRecords05Log),
    parseCapturedDwords<392, 0x18063a560ULL>(capture::kPamTuningRecords06Log),
}};
constexpr std::array<ParsedCapture<214>, kSfbHeaderCount> kSfbCaptures = {{
    parseCapturedBytes<214>(capture::kPamSfbHeader00Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader01Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader02Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader03Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader04Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader05Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader06Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader07Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader08Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader09Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader10Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader11Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader12Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader13Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader14Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader15Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader16Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader17Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader18Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader19Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader20Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader21Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader22Log),
    parseCapturedBytes<214>(capture::kPamSfbHeader23Log),
}};

static_assert(kTuningChoiceHeader.valid && kTuningChoiceHeader.count == 28);
static_assert(kScaleChoiceCapture.valid && kScaleChoiceCapture.count == 28);
static_assert(kClassMapCapture.valid && kClassMapCapture.count == 90);
static_assert(kRawCoefficientCapture.valid && kRawCoefficientCapture.count == 168);
static_assert(kModeCoefficientCapture.valid && kModeCoefficientCapture.count == 168);
static_assert(kClassCurveCapture.valid && kClassCurveCapture.count == 196);
static_assert(kAuxiliaryCapture.valid && kAuxiliaryCapture.count == 248);
static_assert(kTuningCaptures[0].valid && kTuningCaptures[0].count == 392);
static_assert(kTuningCaptures[1].valid && kTuningCaptures[1].count == 392);
static_assert(kTuningCaptures[2].valid && kTuningCaptures[2].count == 392);
static_assert(kTuningCaptures[3].valid && kTuningCaptures[3].count == 392);
static_assert(kTuningCaptures[4].valid && kTuningCaptures[4].count == 392);
static_assert(kTuningCaptures[5].valid && kTuningCaptures[5].count == 392);
static_assert(kTuningCaptures[6].valid && kTuningCaptures[6].count == 392);

constexpr std::size_t sfbBandCount(std::size_t index) noexcept
{
    return readLittleEndian16(kSfbCaptures[index].bytes.data() + 2);
}

constexpr bool sfbCapturesValid() noexcept
{
    for (std::size_t i = 0; i < kSfbHeaderCount; ++i) {
        const auto& captureData = kSfbCaptures[i];
        if (!captureData.valid || captureData.size < kSfbEdgesOffset + 4)
            return false;
        const std::size_t bandCount = sfbBandCount(i);
        const std::uint16_t expectedUnit = (i % 2 == 0) ? 1024 : 128;
        const std::size_t maxBandCount = (i % 2 == 0)
            ? kPamLongBandCountLimit : kPamShortBandCountLimit;
        if (bandCount == 0 || bandCount > maxBandCount ||
            readLittleEndian16(captureData.bytes.data()) != expectedUnit ||
            readLittleEndian16(captureData.bytes.data() + 4) != expectedUnit ||
            captureData.size != kSfbEdgesOffset + 2 * (bandCount + 1))
            return false;
        if (readLittleEndian16(captureData.bytes.data() + captureData.size - 2) != expectedUnit)
            return false;
    }
    return true;
}
static_assert(sfbCapturesValid());

constexpr std::size_t sfbRawByteCount() noexcept
{
    std::size_t total = 0;
    for (const auto& captureData : kSfbCaptures)
        total += captureData.size;
    return total;
}

constexpr std::size_t sfbEdgeWordCount() noexcept
{
    std::size_t total = 0;
    for (std::size_t i = 0; i < kSfbHeaderCount; ++i)
        total += sfbBandCount(i) + 1;
    return total;
}

constexpr std::size_t kSfbRawByteCount = sfbRawByteCount();
constexpr std::size_t kSfbEdgeWordCount = sfbEdgeWordCount();

class NativePamModelTableStorage final {
public:
    NativePamModelTableStorage() noexcept
    {
        std::memcpy(floatWords.data(), kNativeScalarWordBits, sizeof(kNativeScalarWordBits));
        for (std::size_t i = 0; i < 13; ++i) {
            frequencyClassBoundaries[i] = static_cast<std::int32_t>(
                kFrequencyClassBoundaryWords[i]);
        }
        std::memcpy(classBiases.data(), kClassBiasBytes, sizeof(kClassBiasBytes));
        for (std::size_t i = 0; i < kTuningChoiceCount; ++i) {
            const std::size_t wordOffset = i * 4;
            tuningChoices[i].threshold = floatFromBits(kTuningChoiceHeader.words[wordOffset]);
            tuningChoices[i].reserved04 = kTuningChoiceHeader.words[wordOffset + 1];
            tuningChoices[i].records = tuningRecords[i].data();
            for (std::size_t recordIndex = 0; recordIndex < kTuningRecordCount;
                 ++recordIndex) {
                const std::size_t recordWordOffset = recordIndex * 14;
                const auto& words = kTuningCaptures[i].words;
                auto& record = tuningRecords[i][recordIndex];
                for (std::size_t valueIndex = 0; valueIndex < 8; ++valueIndex) {
                    record.curveValues[valueIndex] = floatFromBits(
                        words[recordWordOffset + valueIndex]);
                }
                record.profile0OtherChannels = floatFromBits(words[recordWordOffset + 8]);
                record.profileNonzeroOtherChannels = floatFromBits(words[recordWordOffset + 9]);
                record.profile0SingleChannel = floatFromBits(words[recordWordOffset + 10]);
                record.profileNonzeroSingleChannel = floatFromBits(words[recordWordOffset + 11]);
                record.value30 = words[recordWordOffset + 12];
                record.value34 = words[recordWordOffset + 13];
            }
        }
        for (std::size_t i = 0; i < kTuningChoiceCount; ++i) {
            const std::size_t wordOffset = i * 4;
            scaleChoices[i] = {
                floatFromBits(kScaleChoiceCapture.words[wordOffset]),
                floatFromBits(kScaleChoiceCapture.words[wordOffset + 1]),
                floatFromBits(kScaleChoiceCapture.words[wordOffset + 2]),
                floatFromBits(kScaleChoiceCapture.words[wordOffset + 3]),
            };
        }
        for (std::size_t wordIndex = 0; wordIndex < kClassMapCapture.count; ++wordIndex) {
            const std::uint32_t word = kClassMapCapture.words[wordIndex];
            classMap[wordIndex * 4] = static_cast<std::uint8_t>(word);
            classMap[wordIndex * 4 + 1] = static_cast<std::uint8_t>(word >> 8);
            classMap[wordIndex * 4 + 2] = static_cast<std::uint8_t>(word >> 16);
            classMap[wordIndex * 4 + 3] = static_cast<std::uint8_t>(word >> 24);
        }
        for (std::size_t row = 0; row < kCoefficientRowCount; ++row) {
            const std::size_t wordOffset = row * 6;
            for (std::size_t word = 0; word < 6; ++word)
                rawCoefficientRows[row].words[word] = kRawCoefficientCapture.words[wordOffset + word];
            modeCoefficientRows[row].rampSpan =
                floatFromBits(kModeCoefficientCapture.words[wordOffset]);
            modeCoefficientRows[row].rampCenter =
                floatFromBits(kModeCoefficientCapture.words[wordOffset + 1]);
            for (std::size_t word = 0; word < 4; ++word) {
                modeCoefficientRows[row].words[word] =
                    kModeCoefficientCapture.words[wordOffset + word + 2];
            }
            const std::size_t curveWordOffset = row * 7;
            for (std::size_t value = 0; value < 7; ++value) {
                classCurveRows[row].values[value] = floatFromBits(
                    kClassCurveCapture.words[curveWordOffset + value]);
            }
        }
        for (std::size_t i = 0; i < 8; ++i)
            tuningCurveKnots[i] = floatFromBits(kTuningCurveKnotWords[i]);
        for (std::size_t i = 0; i < kAuxiliaryThresholdCount; ++i) {
            auxiliaryBitrateThresholds[i] = static_cast<std::int32_t>(
                kAuxiliaryCapture.words[i]);
        }
        for (std::size_t i = 0; i < kAuxiliaryRateRowCount * 5; ++i)
            auxiliaryRateWords[i] = kAuxiliaryCapture.words[8 + i];
        for (std::size_t i = 0; i < kAuxiliaryScaleRowCount * 4; ++i) {
            auxiliaryScaleRows[i] = floatFromBits(
                kAuxiliaryCapture.words[128 + i]);
        }
        std::size_t rawOffset = 0;
        std::size_t edgeOffset = 0;
        for (std::size_t i = 0; i < kSfbHeaderCount; ++i) {
            const auto& captureData = kSfbCaptures[i];
            std::memcpy(sfbRawHeaders.data() + rawOffset,
                        captureData.bytes.data(), captureData.size);
            rawOffset += captureData.size;
            const std::size_t bandCount = sfbBandCount(i);
            auto& view = sfbTables[i];
            view.edgeCount = static_cast<std::uint16_t>(bandCount);
            view.edges = sfbEdges.data() + edgeOffset;
            for (std::size_t edge = 0; edge <= bandCount; ++edge) {
                sfbEdges[edgeOffset + edge] = readLittleEndian16(
                    captureData.bytes.data() + kSfbEdgesOffset + edge * 2);
            }
            edgeOffset += bandCount + 1;
        }

        PamModelNativeData& native = tables.nativeData;
        native.floatWords63AE2C = floatWords.data();
        native.floatWordCount63AE2C = floatWords.size();
        native.doubleValue633408 = doubleFromBits(0x3ff0000000000000ULL);
        native.floatValue635B7C = floatFromBits(0x3f800000u);
        native.floatValue636920 = floatFromBits(0x3f000000u);
        native.floatValue636948 = floatFromBits(0x447a0000u);
        native.floatValue636950 = floatFromBits(0x7149f2cau);
        native.vectorValues635FC0 = vectorValues.data();
        native.vectorValueCount635FC0 = vectorValues.size();
        native.floatValue6370D8 = floatFromBits(0x42fe0000u);
        native.floatValue6372B0 = floatFromBits(0x461c4000u);
        native.floatValue6372B4 = floatFromBits(0xbf800000u);
        native.floatValue6374B8 = floatFromBits(0x3e99999au);
        native.floatValue6374C4 = floatFromBits(0x3f400000u);
        native.floatValue6374C8 = floatFromBits(0x3f666666u);
        native.floatValue6374E4 = floatFromBits(0x3fa66666u);
        native.floatValue6374E8 = floatFromBits(0x3fc00000u);
        native.floatValue63BFE4 = floatFromBits(0x463b8000u);
        native.floatValue641830 = floatFromBits(kAuxiliaryCapture.words[224]);
        native.floatValue641840 = floatFromBits(kAuxiliaryCapture.words[228]);
        native.floatValue641844 = floatFromBits(kAuxiliaryCapture.words[229]);
        native.floatValue641848 = floatFromBits(kAuxiliaryCapture.words[230]);
        native.frequencyClassBoundaries = frequencyClassBoundaries.data();
        native.frequencyClassBoundaryCount = frequencyClassBoundaries.size();
        native.classBiases637DB8 = classBiases.data();
        native.classBiasCount637DB8 = classBiases.size();
        native.floatValue63F600 = floatFromBits(0x3eaa152du);
        native.floatValue63F608 = floatFromBits(0x42800000u);

        tables.tuningChoices = tuningChoices.data();
        tables.tuningChoiceCount = tuningChoices.size();
        tables.tuningRecordCountPerChoice = kTuningRecordCount;
        tables.scaleChoices = scaleChoices.data();
        tables.scaleChoiceCount = scaleChoices.size();
        tables.classMap = classMap.data();
        tables.classMapRows = kClassMapRowCount;
        tables.classMapColumns = kClassMapColumnCount;
        tables.rawCoefficientRows = rawCoefficientRows.data();
        tables.rawCoefficientRowCount = rawCoefficientRows.size();
        tables.modeCoefficientRows = modeCoefficientRows.data();
        tables.modeCoefficientRowCount = modeCoefficientRows.size();
        tables.classCurveRows = classCurveRows.data();
        tables.classCurveRowCount = classCurveRows.size();
        tables.tuningCurveKnots = tuningCurveKnots.data();
        tables.tuningCurveKnotCount = tuningCurveKnots.size();
        tables.curveEncodeWords = NativePsychoacousticEncodedFloatWords();
        tables.curveEncodeWordCount = NativePsychoacousticEncodedFloatWordCount();
        tables.auxiliaryBitrateThresholds = auxiliaryBitrateThresholds.data();
        tables.auxiliaryBitrateThresholdCount = auxiliaryBitrateThresholds.size();
        tables.auxiliaryRateWords = auxiliaryRateWords.data();
        tables.auxiliaryRateWordCount = auxiliaryRateWords.size();
        tables.auxiliaryScaleRows = auxiliaryScaleRows.data();
        tables.auxiliaryScaleRowCount = kAuxiliaryScaleRowCount;
    }

    const PamModelStaticTables& getTables() const noexcept { return tables; }

    const PamModelBandTableView* findBandTable(
        int frameLength, float sampleRate, int blockType) const noexcept
    {
        if (frameLength != 1024 || (blockType != 0 && blockType != 2))
            return nullptr;
        for (std::size_t rateIndex = 0; rateIndex < kSfbRateCount; ++rateIndex) {
            if (sampleRate == floatFromBits(kSfbSampleRateBits[rateIndex])) {
                const std::size_t headerIndex = rateIndex * 2 + (blockType == 2 ? 1 : 0);
                return &sfbTables[headerIndex];
            }
        }
        return nullptr;
    }

private:
    std::array<std::uint32_t, kNativeFloatWordCount> floatWords{};
    std::array<std::int32_t, 13> frequencyClassBoundaries{};
    std::array<std::int8_t, 12> classBiases{};
    std::array<std::array<PamModelTuningRecord, kTuningRecordCount>, kTuningChoiceCount>
        tuningRecords{};
    std::array<PamModelFrequencyChoice, kTuningChoiceCount> tuningChoices{};
    std::array<PamModelScaleFrequencyRecord, kTuningChoiceCount> scaleChoices{};
    std::array<std::uint8_t, kClassMapRowCount * kClassMapColumnCount> classMap{};
    std::array<PamModelRawCoefficientRow, kCoefficientRowCount> rawCoefficientRows{};
    std::array<PamModelModeCoefficientRow, kCoefficientRowCount> modeCoefficientRows{};
    std::array<PamModelClassCurveRow, kCoefficientRowCount> classCurveRows{};
    std::array<float, 8> tuningCurveKnots{};
    std::array<float, 4> vectorValues = {{
        floatFromBits(kVectorValueWords[0]), floatFromBits(kVectorValueWords[1]),
        floatFromBits(kVectorValueWords[2]), floatFromBits(kVectorValueWords[3]),
    }};
    std::array<std::int32_t, kAuxiliaryThresholdCount> auxiliaryBitrateThresholds{};
    std::array<std::uint32_t, kAuxiliaryRateRowCount * 5> auxiliaryRateWords{};
    std::array<float, kAuxiliaryScaleRowCount * 4> auxiliaryScaleRows{};
    std::array<std::uint8_t, kSfbRawByteCount> sfbRawHeaders{};
    std::array<std::uint16_t, kSfbEdgeWordCount> sfbEdges{};
    std::array<PamModelBandTableView, kSfbHeaderCount> sfbTables{};
    PamModelStaticTables tables{};
};

const NativePamModelTableStorage& nativePamModelTableStorage() noexcept
{
    static const NativePamModelTableStorage storage;
    return storage;
}

}  // namespace

const PamModelStaticTables& GetNativePamModelStaticTables() noexcept
{
    return nativePamModelTableStorage().getTables();
}

NativePamSfbHeaderCapture GetNativePamSfbHeaderCapture(
    const std::size_t headerIndex) noexcept
{
    if (headerIndex >= kSfbCaptures.size())
        return {nullptr, 0};
    const auto& capture = kSfbCaptures[headerIndex];
    return {capture.bytes.data(), capture.size};
}

const PamModelBandTableView* FindNativePamModelBandTable(
    int frameLength, float sampleRate, int blockType) noexcept
{
    return nativePamModelTableStorage().findBandTable(frameLength, sampleRate, blockType);
}

}  // namespace catb::aac::recovered
