#include "psychoacoustic_configuration.h"

#include "psychoacoustic_kernels.h"
#include "psychoacoustic_native_data.h"
#include "detail/portable_numeric.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#include <string_view>
// #include <xmmintrin.h>  // Retained CPU-specific dependencies.
// #include <emmintrin.h>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(sizeof(double) == 8);

constexpr std::size_t kNativeConfigurationBytes = 0x1D8;
constexpr std::size_t kNativeParameterBytes = 0x1C8;
constexpr std::size_t kNativeChannelOffset = 0x10;
constexpr std::size_t kNativeChannelStride = 0x30;
constexpr std::size_t kNativeChannelCapacity = 8;
constexpr std::size_t kNativeLongPlanOffset = 0x20;
constexpr std::size_t kNativeShortPlanOffset = 0x28;
constexpr std::size_t kNativeAverageOffset = 0x198;
constexpr std::size_t kNativeTailModeOffset = 0x1A0;
constexpr std::size_t kNativePlanBytes = 0x40;
constexpr std::size_t kSfbHeaderCapacity = 0xE0;
constexpr std::uint32_t kFrameLength = 1024;
constexpr std::uint32_t kMaxLongBands = 51;
constexpr std::uint32_t kMaxShortBands = 15;
constexpr std::uint32_t kMaxPlanWindowCount = 2 * kFrameLength;
constexpr std::uint32_t kMaxSfbHeaders = 24;
constexpr std::uint32_t kSelectionTableBytes = 264;
static_assert(kNativeChannelCapacity == 8);

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double doubleFromBits(std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t floatBits(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

std::uint64_t doubleBits(double value) noexcept
{
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

#if 0  // Retained original scalar SSE/SSE2 arithmetic wrappers.
float addFloat(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float subtractFloat(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float multiplyFloat(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float divideFloat(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
double addDouble(double first, double second) noexcept
{ return _mm_cvtsd_f64(_mm_add_sd(_mm_set_sd(first), _mm_set_sd(second))); }
double subtractDouble(double first, double second) noexcept
{ return _mm_cvtsd_f64(_mm_sub_sd(_mm_set_sd(first), _mm_set_sd(second))); }
double multiplyDouble(double first, double second) noexcept
{ return _mm_cvtsd_f64(_mm_mul_sd(_mm_set_sd(first), _mm_set_sd(second))); }
#endif

float addFloat(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}
float subtractFloat(float first, float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}
float multiplyFloat(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}
float divideFloat(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}
double addDouble(double first, double second) noexcept
{
    return detail::AddFloat64(first, second);
}
double subtractDouble(double first, double second) noexcept
{
    return detail::SubtractFloat64(first, second);
}
double multiplyDouble(double first, double second) noexcept
{
    return detail::MultiplyFloat64(first, second);
}

std::uint16_t readU16(const std::uint8_t* bytes) noexcept
{
    return static_cast<std::uint16_t>(bytes[0]) |
           static_cast<std::uint16_t>(static_cast<std::uint16_t>(bytes[1]) << 8);
}

std::uint32_t readU32(const std::uint8_t* bytes) noexcept
{
    std::uint32_t value;
    std::memcpy(&value, bytes, sizeof(value));
    return value;
}

float readFloat(const std::uint8_t* bytes) noexcept
{
    return floatFromBits(readU32(bytes));
}

void writeU32(std::uint8_t* bytes, std::uint32_t value) noexcept
{
    std::memcpy(bytes, &value, sizeof(value));
}

void writeU64(std::uint8_t* bytes, std::uint64_t value) noexcept
{
    std::memcpy(bytes, &value, sizeof(value));
}

void writePointer(std::uint8_t* bytes, const void* pointer) noexcept
{
    const std::uintptr_t value = reinterpret_cast<std::uintptr_t>(pointer);
    std::memcpy(bytes, &value, sizeof(value));
}

void writeFloat(std::uint8_t* bytes, float value) noexcept
{
    writeU32(bytes, floatBits(value));
}

std::int32_t signed32(std::uint32_t bits) noexcept
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? value : value - 0x100000000LL);
}

std::int32_t truncateFloat(float value) noexcept
{
    return static_cast<std::int32_t>(value);
}

bool finiteFloat(float value) noexcept
{
    return (floatBits(value) & 0x7F800000u) != 0x7F800000u;
}

bool finiteDouble(double value) noexcept
{
    return (doubleBits(value) & 0x7FF0000000000000ULL) !=
           0x7FF0000000000000ULL;
}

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

constexpr bool isHexWhitespace(char value) noexcept
{
    return value == ' ' || value == '\t' || value == '\r' || value == '\n';
}

constexpr std::size_t hexByteCount(std::string_view source) noexcept
{
    std::size_t sourceOffset = 0;
    std::size_t count = 0;
    while (sourceOffset < source.size()) {
        while (sourceOffset < source.size() &&
               isHexWhitespace(source[sourceOffset]))
            ++sourceOffset;
        if (sourceOffset == source.size())
            break;
        if (sourceOffset + 1 >= source.size() ||
            hexDigit(source[sourceOffset]) < 0 ||
            hexDigit(source[sourceOffset + 1]) < 0)
            return static_cast<std::size_t>(-1);
        ++count;
        sourceOffset += 2;
    }
    return count;
}

bool decodeHex(std::string_view source, std::uint8_t* destination,
               std::size_t capacity, std::size_t expectedBytes) noexcept
{
    std::size_t sourceOffset = 0;
    std::size_t destinationOffset = 0;
    while (sourceOffset < source.size()) {
        while (sourceOffset < source.size() &&
               isHexWhitespace(source[sourceOffset]))
            ++sourceOffset;
        if (sourceOffset == source.size())
            break;
        if (sourceOffset + 1 >= source.size() || destinationOffset >= capacity)
            return false;
        const int high = hexDigit(source[sourceOffset]);
        const int low = hexDigit(source[sourceOffset + 1]);
        if (high < 0 || low < 0)
            return false;
        destination[destinationOffset++] = static_cast<std::uint8_t>(
            (static_cast<unsigned int>(high) << 4) |
            static_cast<unsigned int>(low));
        sourceOffset += 2;
    }
    return destinationOffset == expectedBytes;
}

// Share the model's original SFB captures as complete byte images; width and
// boundary arrays must never come from separate transcriptions.

struct RawSfbDefinition {
    std::uint16_t transformLength;
    std::uint16_t bandCount;
    std::uint16_t blockType;
    std::uint16_t byteCount;
};

constexpr RawSfbDefinition kRawSfbDefinitions[kMaxSfbHeaders] = {
    {1024, 40, 0, 192}, {128, 15, 2, 142},
    {1024, 43, 0, 198}, {128, 15, 2, 142},
    {1024, 43, 0, 198}, {128, 15, 2, 142},
    {1024, 43, 0, 198}, {128, 15, 2, 142},
    {1024, 47, 0, 206}, {128, 15, 2, 142},
    {1024, 47, 0, 206}, {128, 15, 2, 142},
    {1024, 51, 0, 214}, {128, 14, 2, 140},
    {1024, 49, 0, 210}, {128, 14, 2, 140},
    {1024, 49, 0, 210}, {128, 14, 2, 140},
    {1024, 47, 0, 206}, {128, 12, 2, 136},
    {1024, 41, 0, 194}, {128, 12, 2, 136},
    {1024, 41, 0, 194}, {128, 12, 2, 136},
};

struct alignas(16) RawSfbStorage {
    std::array<std::uint16_t, kSfbHeaderCapacity / sizeof(std::uint16_t)> halfwords{};

    const std::uint8_t* data() const noexcept
    {
        return reinterpret_cast<const std::uint8_t*>(halfwords.data());
    }

    std::uint16_t transformLength{};
    std::uint16_t bandCount{};
    std::uint16_t blockType{};
    std::uint16_t byteCount{};
    bool valid{};
};

struct SfbRegistry {
    RawSfbStorage tables[kMaxSfbHeaders]{};
    bool valid{};
};

const SfbRegistry& sfbRegistry() noexcept
{
    static const SfbRegistry registry = []() noexcept {
        SfbRegistry result{};
        result.valid = true;
        for (std::size_t index = 0; index < kMaxSfbHeaders; ++index) {
            const RawSfbDefinition& definition = kRawSfbDefinitions[index];
            RawSfbStorage& storage = result.tables[index];
            storage.transformLength = definition.transformLength;
            storage.bandCount = definition.bandCount;
            storage.blockType = definition.blockType;
            storage.byteCount = definition.byteCount;
            const auto captured = GetNativePamSfbHeaderCapture(index);
            const std::uint32_t expected = 0x6Eu +
                2u * (static_cast<std::uint32_t>(definition.bandCount) + 1u);
            storage.valid = captured.bytes != nullptr &&
                captured.byteCount == definition.byteCount &&
                captured.byteCount <= sizeof(storage.halfwords) &&
                definition.byteCount == expected;
            if (storage.valid)
                std::memcpy(storage.halfwords.data(), captured.bytes, captured.byteCount);
            if (!storage.valid ||
                readU16(storage.data()) != definition.transformLength ||
                readU16(storage.data() + 2) != definition.bandCount ||
                definition.bandCount > (definition.blockType == 0
                    ? kMaxLongBands : kMaxShortBands))
                result.valid = false;
        }
        return result;
    }();
    return registry;
}

struct SfbRateEntry {
    std::uint32_t rateBits;
    std::uint8_t longIndex;
    std::uint8_t shortIndex;
};

constexpr SfbRateEntry kSfbRateEntries[] = {
    {0x45FA0000u, 0, 1},
    {0x462C4400u, 2, 3},
    {0x463B8000u, 4, 5},
    {0x467A0000u, 6, 7},
    {0x46AC4400u, 8, 9},
    {0x46BB8000u, 10, 11},
    {0x46FA0000u, 12, 13},
    {0x472C4400u, 14, 15},
    {0x473B8000u, 16, 17},
    {0x477A0000u, 18, 19},
    {0x47AC4400u, 20, 21},
    {0x47BB8000u, 22, 23},
};

bool selectSfbHeader(float sampleRate, std::uint16_t blockType,
                     PsychoacousticSfbHeaderView& view) noexcept
{
    if (blockType != 0 && blockType != 2)
        return false;
    if (blockType != 0 && blockType != 2)
        return false;
    const SfbRateEntry* rate = nullptr;
    const std::uint32_t bits = floatBits(sampleRate);
    for (const SfbRateEntry& candidate : kSfbRateEntries) {
        if (candidate.rateBits == bits) {
            rate = &candidate;
            break;
        }
    }
    if (rate == nullptr)
        return false;

    const SfbRegistry& registry = sfbRegistry();
    if (!registry.valid)
        return false;
    const std::uint32_t index = blockType == 0
        ? rate->longIndex : rate->shortIndex;
    if (index >= kMaxSfbHeaders)
        return false;
    const RawSfbStorage& storage = registry.tables[index];
    if (!storage.valid || storage.blockType != blockType)
        return false;

    view.nativeBytes = storage.data();
    view.byteCount = storage.byteCount;
    view.sampleRateBits = bits;
    view.transformLength = storage.transformLength;
    view.bandCount = storage.bandCount;
    view.edgeCount = static_cast<std::uint16_t>(storage.bandCount + 1u);
    view.blockType = blockType;
    return true;
}

constexpr char kSelectionTableHex[] = R"HEX(
00 00 00 00 00 00 00 00 00 00 80 3f 00 00 00 00 00 00 00 00 00 00 00 00
01 00 00 00 00 00 80 3f 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00
02 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 00 00 00 00 00 00
03 00 00 00 00 00 80 3f 00 00 80 3f 00 00 00 00 00 00 00 00 00 00 00 00
04 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 00 00 00 00 00 00
05 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 00 00
06 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 00 00
07 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f
08 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 00 00
09 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f
0a 00 00 00 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f 00 00 80 3f
)HEX";

static_assert(hexByteCount(kSelectionTableHex) == kSelectionTableBytes);

struct SelectionTable {
    std::array<std::uint8_t, kSelectionTableBytes> bytes{};
    bool valid{};
};

const SelectionTable& selectionTable() noexcept
{
    static const SelectionTable table = []() noexcept {
        SelectionTable result{};
        result.valid = decodeHex(kSelectionTableHex, result.bytes.data(),
                                 result.bytes.size(), result.bytes.size());
        return result;
    }();
    return table;
}

bool selectCoefficientRow(std::uint32_t tableKey, std::uint32_t& row) noexcept
{
    const SelectionTable& table = selectionTable();
    if (!table.valid)
        return false;

    row = 0;
    if (tableKey != 0) {
        for (std::uint32_t candidate = 1; candidate <= 10; ++candidate) {
            if (tableKey == readU32(
                    table.bytes.data() + candidate * 0x18u + 4u)) {
                row = candidate;
                break;
            }
            if (candidate == 10)
                row = 10;
        }
    }
    return true;
}

bool selectCoefficient(std::uint32_t tableKey, std::uint32_t coefficientIndex,
                       float& coefficient) noexcept
{
    if (coefficientIndex >= 4)
        return false;
    std::uint32_t row = 0;
    if (!selectCoefficientRow(tableKey, row))
        return false;
    const SelectionTable& table = selectionTable();
    const std::uint32_t bits = readU32(
        table.bytes.data() + row * 0x18u + 8u + coefficientIndex * 4u);
    coefficient = floatFromBits(bits);
    return true;
}

// 605760 selector-zero finite path. The correction is formed by the range
// reducer; the incoming XMM1 value is not part of this unary interface.
double finiteSelectorZeroTrig(double angle) noexcept
{
    constexpr std::uint64_t kAbsMask = 0x7FFFFFFFFFFFFFFFULL;
    constexpr std::uint64_t kQuarterPiBits = 0x3FE921FB54442D18ULL;
    constexpr std::uint64_t kSmallAngleBits = 0x3F20000000000000ULL;
    constexpr std::uint64_t kTinyAngleBits = 0x3E40000000000000ULL;
    constexpr std::uint64_t kRangeLimitBits = 0x411E848000000000ULL;
    constexpr std::uint64_t kOneBits = 0x3FF0000000000000ULL;
    constexpr std::uint64_t kHalfBits = 0x3FE0000000000000ULL;
    constexpr std::uint64_t kNegativeHalfBits = 0xBFE0000000000000ULL;
    constexpr std::uint64_t kTwoOverPiBits = 0x3FE45F306DC9C883ULL;
    constexpr std::uint64_t kPiOverTwoHighBits = 0x3FF921FB54400000ULL;
    constexpr std::uint64_t kPiOverTwoLowBits = 0x3DD0B4611A626331ULL;
    constexpr std::uint64_t kPiOverTwoMiddleBits = 0x3DD0B4611A600000ULL;
    constexpr std::uint64_t kPiOverTwoTailBits = 0x3BA3198A2E037073ULL;
    constexpr std::uint64_t kCosC0Bits = 0x3FA5555555555555ULL;
    constexpr std::uint64_t kCosC1Bits = 0xBF56C16C16C16967ULL;
    constexpr std::uint64_t kCosC2Bits = 0x3EFA01A019F4EC91ULL;
    constexpr std::uint64_t kCosC3Bits = 0xBE927E4FA17F667BULL;
    constexpr std::uint64_t kCosC4Bits = 0x3E21EEB690382EECULL;
    constexpr std::uint64_t kCosC5Bits = 0xBDA907DB47258AA7ULL;
    constexpr std::uint64_t kSinC0Bits = 0xBFC5555555555555ULL;
    constexpr std::uint64_t kSinC1Bits = 0x3F81111111110BB3ULL;
    constexpr std::uint64_t kSinC2Bits = 0xBF2A01A019E83E5CULL;
    constexpr std::uint64_t kSinC3Bits = 0x3EC71DE3796CDE01ULL;
    constexpr std::uint64_t kSinC4Bits = 0xBE5AE600B42FDFA7ULL;
    constexpr std::uint64_t kSinC5Bits = 0x3DE5E0B2F9A43BB8ULL;
    constexpr std::uint64_t kQuietNanBits = 0x7FF8000000000000ULL;

    const std::uint64_t originalBits = doubleBits(angle);
    const std::uint64_t absoluteBits = originalBits & kAbsMask;
    if (!finiteDouble(angle))
        return doubleFromBits(kQuietNanBits);

    const double one = doubleFromBits(kOneBits);
    const double half = doubleFromBits(kHalfBits);
    if (absoluteBits < kQuarterPiBits) {
        if (absoluteBits < kTinyAngleBits)
            return one;
        if (absoluteBits < kSmallAngleBits) {
            const double square = multiplyDouble(angle, angle);
            return subtractDouble(one, multiplyDouble(square, half));
        }

        const double square = multiplyDouble(angle, angle);
        const double fourth = multiplyDouble(square, square);
        double dVar2 = addDouble(
            multiplyDouble(square, doubleFromBits(kNegativeHalfBits)), one);
        double result = subtractDouble(one, dVar2);
        result = addDouble(result, multiplyDouble(
            square, doubleFromBits(kNegativeHalfBits)));
        double term = addDouble(
            multiplyDouble(doubleFromBits(kCosC1Bits), square),
            doubleFromBits(kCosC0Bits));
        result = addDouble(result, multiplyDouble(term, fourth));
        term = addDouble(
            multiplyDouble(doubleFromBits(kCosC3Bits), square),
            doubleFromBits(kCosC2Bits));
        result = addDouble(result, multiplyDouble(
            multiplyDouble(fourth, fourth), term));
        term = addDouble(
            multiplyDouble(doubleFromBits(kCosC5Bits), square),
            doubleFromBits(kCosC4Bits));
        result = addDouble(result, multiplyDouble(
            multiplyDouble(multiplyDouble(fourth, fourth), fourth), term));
        dVar2 = addDouble(result, dVar2);
        return dVar2;
    }

    if (absoluteBits >= kRangeLimitBits)
        return doubleFromBits(kQuietNanBits);

    const double absoluteAngle = doubleFromBits(absoluteBits);
    const double quadrantValue = addDouble(
        multiplyDouble(absoluteAngle, doubleFromBits(kTwoOverPiBits)), half);
    const std::uint32_t quadrant = static_cast<std::uint32_t>(quadrantValue);
    const double quadrantAsDouble = static_cast<double>(
        static_cast<std::int32_t>(quadrant));
    const double highProduct = multiplyDouble(
        doubleFromBits(kPiOverTwoHighBits), quadrantAsDouble);
    const double firstRemainder = subtractDouble(absoluteAngle, highProduct);
    double correction = multiplyDouble(
        doubleFromBits(kPiOverTwoLowBits), quadrantAsDouble);
    double reduced = subtractDouble(firstRemainder, correction);
    double highRemainder = firstRemainder;

    const std::int64_t exponentGap = static_cast<std::int64_t>(
        (absoluteBits >> 52) -
        ((doubleBits(reduced) & kAbsMask) >> 52));
    if (exponentGap > 15) {
        const double middleProduct = multiplyDouble(
            doubleFromBits(kPiOverTwoMiddleBits), quadrantAsDouble);
        highRemainder = subtractDouble(firstRemainder, middleProduct);
        const double highPart = subtractDouble(firstRemainder, highRemainder);
        correction = subtractDouble(
            multiplyDouble(doubleFromBits(kPiOverTwoTailBits), quadrantAsDouble),
            subtractDouble(highPart, middleProduct));
        reduced = subtractDouble(highRemainder, correction);
    }
    correction = subtractDouble(
        subtractDouble(highRemainder, reduced), correction);

    const double square = multiplyDouble(reduced, reduced);
    double result;
    if ((quadrant & 1u) == 0u) {
        double first = addDouble(
            multiplyDouble(doubleFromBits(kCosC2Bits), square),
            doubleFromBits(kCosC1Bits));
        first = addDouble(
            multiplyDouble(first, square), doubleFromBits(kCosC0Bits));

        double second = addDouble(
            multiplyDouble(doubleFromBits(kCosC5Bits), square),
            doubleFromBits(kCosC4Bits));
        second = addDouble(
            multiplyDouble(second, square), doubleFromBits(kCosC3Bits));
        // 6058F0 groups C0..C2 and C3..C5 without repeating C2.
        const double squareSquared = multiplyDouble(square, square);
        const double squareCubed = multiplyDouble(squareSquared, square);
        second = multiplyDouble(second, squareCubed);
        first = addDouble(first, second);
        first = multiplyDouble(first, squareSquared);

        const double halfSquare = multiplyDouble(half, square);
        double compensation = addDouble(
            subtractDouble(halfSquare, one), one);
        compensation = subtractDouble(
            compensation, multiplyDouble(square, half));
        compensation = subtractDouble(
            compensation, multiplyDouble(correction, reduced));
        result = subtractDouble(
            addDouble(first, compensation), subtractDouble(halfSquare, one));
    } else {
        double first = addDouble(
            multiplyDouble(doubleFromBits(kSinC5Bits), square),
            doubleFromBits(kSinC4Bits));
        first = addDouble(
            multiplyDouble(first, square), doubleFromBits(kSinC3Bits));
        first = multiplyDouble(first, square);
        first = multiplyDouble(first, square);
        first = multiplyDouble(first, square);

        double second = addDouble(
            multiplyDouble(doubleFromBits(kSinC2Bits), square),
            doubleFromBits(kSinC1Bits));
        second = addDouble(
            multiplyDouble(second, square), doubleFromBits(kSinC0Bits));
        const double oddPolynomial = addDouble(first, second);
        double firstTerm = multiplyDouble(reduced, square);
        firstTerm = multiplyDouble(firstTerm, oddPolynomial);
        double secondTerm = multiplyDouble(square, half);
        secondTerm = multiplyDouble(secondTerm, correction);
        result = addDouble(correction, subtractDouble(firstTerm, secondTerm));
        result = addDouble(result, reduced);
    }

    if (((quadrant + 1u) & 2u) != 0u)
        result = subtractDouble(0.0, result);
    return result;
}

constexpr char kF405AB0DataExactHex[] = R"HEX(
9a 99 d9 3f 71 3d aa 3f cd cc cc 3f 71 3d aa 3f 9a 99 b9 3f 9a 99 b9 3f
00 00 c0 3f 00 00 c0 3f 29 5c af 3f 29 5c af 3f 33 33 b3 3f 00 00 00 00
00 00 00 40 00 00 c0 3f 66 66 e6 3f 00 00 c0 3f cd cc cc 3f cd cc cc 3f
33 33 d3 3f 33 33 d3 3f 66 66 c6 3f 66 66 c6 3f cd cc cc 3f 00 00 00 00
00 00 e0 3f 33 33 b3 3f 33 33 b3 3f 33 33 b3 3f 33 33 b3 3f 33 33 b3 3f
33 33 b3 3f 33 33 b3 3f 33 33 b3 3f 33 33 b3 3f 33 33 b3 3f 00 00 00 00
33 33 33 40 9a 99 19 40 9a 99 19 40 9a 99 19 40 9a 99 19 40 9a 99 19 40
9a 99 19 40 9a 99 19 40 9a 99 19 40 9a 99 19 40 9a 99 19 40 00 00 00 00
cd cc 4c 40 9a 99 39 40 9a 99 39 40 9a 99 39 40 9a 99 39 40 9a 99 39 40
9a 99 39 40 9a 99 39 40 9a 99 39 40 9a 99 39 40 9a 99 39 40 8f c2 f5 3d
ec 51 38 3f 85 eb 51 3f 3d 0a 57 3f 1a 2f 5d 3f 8f c2 75 3f 73 68 91 3f
cd cc ac 3f 9a 99 d9 3f 47 55 55 40 00 00 d0 40 00 8c 62 46 00 60 6a 46
00 60 86 46 9a 1d 9c 46 00 43 2c 47 00 00 00 00
)HEX";
static_assert(hexByteCount(kF405AB0DataExactHex) == 304);

struct F405AB0Data {
    std::array<std::uint8_t, 304> bytes{};
    bool valid{};
};

const F405AB0Data& f405ab0Data() noexcept
{
    static const F405AB0Data data = []() noexcept {
        F405AB0Data result{};
        result.valid = decodeHex(kF405AB0DataExactHex, result.bytes.data(),
                                 result.bytes.size(), result.bytes.size());
        return result;
    }();
    return data;
}

float f405ab0Float(std::uint32_t byteOffset) noexcept
{
    return readFloat(f405ab0Data().bytes.data() + byteOffset);
}

float f405ab0Table(std::uint32_t tableOffset,
                   std::uint32_t tableIndex) noexcept
{
    return f405ab0Float(tableOffset + 4u * tableIndex);
}

constexpr std::uint32_t kRateLimitAF20 = 0x46BB8200u;
constexpr std::uint32_t kRateLimitAF10 = 0x46BB6C00u;
constexpr std::uint32_t kRateLimitAEF8 = 0x4679D800u;
constexpr std::uint32_t kRateLimitAF04 = 0x467A0400u;
constexpr std::uint32_t kRateLimitAF18 = 0x46BB8000u;
constexpr std::uint32_t kRateLimitBFE4 = 0x463B8000u;
constexpr std::uint32_t kRateLimitAF3C = 0x472C4400u;
constexpr std::uint32_t kRateLimitAF40 = 0x473B8000u;
constexpr std::uint32_t kFloat636920 = 0x3F000000u;
constexpr std::uint32_t kFloat635B7C = 0x3F800000u;
constexpr std::uint32_t kFloat6374B4 = 0x3E800000u;
constexpr std::uint32_t kFloat6374C8 = 0x3F666666u;
constexpr std::uint32_t kFloat63741C = 0x3F733333u;
constexpr std::uint32_t kFloat635FB4 = 0x3FA00000u;
constexpr std::uint32_t kFloat63B7E4 = 0x3E19999Au;
constexpr std::uint32_t kFloat63AE50 = 0x3F99999Au;
constexpr std::uint32_t kFloat63AE58 = 0x3FF33333u;
constexpr std::uint32_t kFloat6372A8 = 0x40000000u;
constexpr std::uint32_t kF405E50Word18063BC44 = 0x3F6F1AA0u;

float f405600(float first, float second, std::uint32_t third) noexcept
{
    const float one = floatFromBits(kFloat635B7C);
    const float scale = floatFromBits(kFloat636920);
    const float range = multiplyFloat(static_cast<float>(third), scale);

    float fraction = subtractFloat(one, divideFloat(first, range));
    float clampedFraction = one;
    if (fraction <= one)
        clampedFraction = fraction;
    fraction = 0.0f;
    if (0.0f <= clampedFraction)
        fraction = clampedFraction;

    float ramp = one;
    if (first < multiplyFloat(range, scale)) {
        ramp = multiplyFloat(range, floatFromBits(kFloat6374B4));
        if (first <= ramp) {
            ramp = 0.0f;
        } else {
            ramp = divideFloat(subtractFloat(first, ramp), ramp);
        }
    }

    float shape = multiplyFloat(
        addFloat(multiplyFloat(subtractFloat(second, one), ramp), one), fraction);
    const float ceiling = floatFromBits(kFloat6374C8);
    if (ceiling < shape)
        shape = ceiling;
    return multiplyFloat(subtractFloat(one, shape), range);
}

void f405e50(std::uint8_t* record, float target, float ratio,
             std::uint32_t rawArgument5, std::uint8_t rawArgument12,
             bool correctionFlag) noexcept
{
    const float sampleRate = readFloat(record + 0x18);
    float sampleHalf = multiplyFloat(
        sampleRate, floatFromBits(kFloat636920));
    const float originalTarget = target;
    const float factor = f405ab0Float(0x104);
    const float highLimit = f405ab0Float(0x118);
    const bool exactRawMatch =
        static_cast<std::uint32_t>(truncateFloat(sampleRate)) == rawArgument5;
    float fVar4 = originalTarget;
    float fVar5 = 0.0f;
    float maximum = 0.0f;

    if (exactRawMatch) {
        fVar5 = floatFromBits(kF405E50Word18063BC44);
        if (rawArgument12 == 0) {
            if (multiplyFloat(sampleHalf, f405ab0Float(0x100)) < target) {
                writeFloat(record + 0x08, sampleHalf);
                writeFloat(record, sampleHalf);
                fVar5 = 0.0f;
                writeFloat(record + 0x0C, 0.0f);
                target = sampleHalf;
                goto finish_parameters;
            }
            writeFloat(record + 0x08, target);
            fVar5 = multiplyFloat(target, factor);
            if (highLimit < fVar5) {
                writeFloat(record, target);
                fVar5 = 0.0f;
                writeFloat(record + 0x0C, 0.0f);
                goto finish_parameters;
            }
            if (fVar5 <= sampleHalf)
                sampleHalf = fVar5;
            writeFloat(record, sampleHalf);
            goto finish_ratio;
        }
    } else {
        if (sampleHalf <= target)
            fVar4 = sampleHalf;
        target = fVar4;
        if (highLimit < multiplyFloat(fVar4, factor)) {
            fVar5 = f405ab0Float(0x0FC);
            if (rawArgument12 == 0)
                goto finish_limited;
        } else if (rawArgument12 == 0) {
            fVar5 = fVar4;
            const float quotient = divideFloat(sampleHalf, factor);
            if (quotient <= fVar4)
                fVar5 = quotient;
            writeFloat(record + 0x08, fVar5);
            const float scaled = multiplyFloat(fVar5, factor);
            if (scaled <= sampleHalf)
                sampleHalf = scaled;
            writeFloat(record, sampleHalf);
            target = readFloat(record + 0x08);
            goto finish_ratio;
        }
        fVar5 = floatFromBits(kF405E50Word18063BC44);
    }

finish_limited:
    fVar4 = target;
    maximum = multiplyFloat(sampleHalf, fVar5);
    if (maximum <= target)
        fVar4 = maximum;
    writeFloat(record + 0x08, fVar4);
    writeFloat(record, fVar4);
    writeFloat(record + 0x0C, fVar4);
    fVar5 = subtractFloat(sampleRate, readFloat(record + 0x08));
    goto finish_parameters;

finish_ratio:
    writeFloat(record + 0x0C,
               multiplyFloat(target, f405ab0Float(0x0FC)));
    fVar5 = readFloat(record);
    target = fVar4;

finish_parameters:
    writeFloat(record + 0x10, fVar5);
    if (correctionFlag) {
        float selected = readFloat(record + 0x08);
        const float lowerLimit = f405ab0Float(0x120);
        if (selected <= lowerLimit)
            selected = lowerLimit;
        writeFloat(record + 0x08, selected);
        float upperLimit = selected;
        const float maximum = f405ab0Float(0x124);
        if (upperLimit <= maximum)
            upperLimit = maximum;
        writeFloat(record, upperLimit);
        if (highLimit < multiplyFloat(target, factor)) {
            if (rawArgument12 == 0) {
                writeFloat(record + 0x0C, 0.0f);
                writeFloat(record + 0x10, 0.0f);
            } else {
                writeFloat(record + 0x0C, readFloat(record + 0x08));
                writeFloat(record + 0x10,
                           subtractFloat(sampleRate, readFloat(record + 0x08)));
            }
        } else {
            const float quotient = divideFloat(upperLimit, readFloat(record + 0x08));
            writeFloat(record + 0x0C, multiplyFloat(
                subtractFloat(floatFromBits(kFloat6372A8), quotient),
                readFloat(record + 0x08)));
            writeFloat(record + 0x10, readFloat(record));
        }
    }
    writeU32(record + 0x14, 0x42700000u);
    writeFloat(record + 0x04,
               divideFloat(readFloat(record + 0x08), ratio));
}

void f405ab0(std::uint8_t* record,
             const PsychoacousticConfigurationInput& input,
             float tableCoefficient) noexcept
{
    const std::uint32_t rawArgument4 = readU32(record + 0x1C);
    const std::uint32_t tableKey = input.selection->tableKey;
    const std::uint32_t argument7Byte = input.rawArgument7 & 0xFFu;
    const std::int32_t argument9Signed = signed32(input.rawArgument9);
    const bool argument11 = input.rawArgument11 != 0;
    const bool argument12 = input.rawArgument12 != 0;
    const float sampleRate = readFloat(record + 0x18);
    const float af10 = floatFromBits(kRateLimitAF10);
    const float af20 = floatFromBits(kRateLimitAF20);
    float selected;

    if (!argument11) {
        if (!argument12 || (argument7Byte & 5u) == 0u ||
            af20 <= sampleRate) {
            selected = f405ab0Table(
                argument9Signed == 0x20 ? 0x30u : 0u, tableKey);
        } else if (argument9Signed == 0x20) {
            selected = multiplyFloat(f405ab0Table(0x30u, tableKey),
                                     f405ab0Float(0x10Cu));
        } else {
            selected = multiplyFloat(f405ab0Table(0u, tableKey),
                                     f405ab0Float(0x10Cu));
            if (sampleRate <= af10) {
                if (floatFromBits(kRateLimitAEF8) < sampleRate &&
                    sampleRate < floatFromBits(kRateLimitAF04)) {
                    if (rawArgument4 == 12000u)
                        selected = multiplyFloat(selected,
                                                f405ab0Float(0x0F0u));
                    else if (rawArgument4 == 14000u)
                        selected = multiplyFloat(selected,
                                                f405ab0Float(0x0F8u));
                    else if (rawArgument4 == 16000u)
                        selected = multiplyFloat(selected,
                                                f405ab0Float(0x100u));
                }
            } else if (rawArgument4 == 18000u) {
                selected = multiplyFloat(selected, floatFromBits(kFloat63741C));
            }
        }
    } else if (input.rawArgument8 == 0) {
        if (!argument12) {
            if (argument9Signed != 0x20) {
                selected = f405ab0Table(0x90u, tableKey);
            } else {
                selected = f405ab0Table(0xC0u, tableKey);
                goto finish_table_selection;
            }
            if (argument9Signed != 0x20 &&
                f405ab0Float(0x128u) < sampleRate) {
                const float rawAsFloat = static_cast<float>(rawArgument4);
                if (tableKey == 0) {
                    if (rawAsFloat < multiplyFloat(
                            sampleRate, floatFromBits(kFloat635FB4))) {
                        const float scaled = multiplyFloat(
                            divideFloat(sampleRate, rawAsFloat),
                            floatFromBits(kFloat63B7E4));
                        selected = multiplyFloat(
                            addFloat(scaled, floatFromBits(kFloat63AE50)),
                            selected);
                    }
                } else if (rawAsFloat < sampleRate) {
                    const float scaled = multiplyFloat(
                        divideFloat(sampleRate, rawAsFloat),
                        f405ab0Float(0x0ECu));
                    selected = multiplyFloat(addFloat(
                        scaled, floatFromBits(kFloat635B7C)), selected);
                }
            }
            goto finish_table_selection;
        }
        if (argument9Signed == 0x20) {
            selected = multiplyFloat(f405ab0Table(0xC0u, tableKey),
                                     f405ab0Float(0x108u));
            goto finish_table_selection;
        }
        selected = f405ab0Table(0x90u, tableKey);
        selected = multiplyFloat(selected, f405ab0Float(0x108u));
    } else if (!argument12) {
        selected = f405ab0Table(
            argument9Signed == 0x20 ? 0x90u : 0x60u, tableKey);
        if (argument9Signed != 0x20 &&
            f405ab0Float(0x128u) < sampleRate) {
            const float rawAsFloat = static_cast<float>(rawArgument4);
            if (tableKey == 0) {
                if (rawAsFloat < multiplyFloat(
                        sampleRate, floatFromBits(kFloat635FB4))) {
                    const float scaled = multiplyFloat(
                        divideFloat(sampleRate, rawAsFloat),
                        floatFromBits(kFloat63B7E4));
                    selected = multiplyFloat(
                        addFloat(scaled, floatFromBits(kFloat63AE50)),
                        selected);
                }
            } else if (rawAsFloat < sampleRate) {
                const float scaled = multiplyFloat(
                    divideFloat(sampleRate, rawAsFloat),
                    f405ab0Float(0x0ECu));
                selected = multiplyFloat(addFloat(
                    scaled, floatFromBits(kFloat635B7C)), selected);
            }
        }
        goto finish_table_selection;
    } else if (argument9Signed == 0x20) {
        selected = f405ab0Table(0x90u, tableKey);
        selected = multiplyFloat(selected, f405ab0Float(0x108u));
    } else {
        selected = f405ab0Table(0x60u, tableKey);
        if (af10 < sampleRate && sampleRate < af20) {
            selected = multiplyFloat(selected, floatFromBits(kFloat63AE58));
            if (rawArgument4 < 0x4E21u && tableKey == 0)
                selected = multiplyFloat(selected, f405ab0Float(0x0F4u));
            goto finish_table_selection;
        }
        selected = multiplyFloat(selected, f405ab0Float(0x108u));
    }

finish_table_selection:
    {
        const float twiceSelected = addFloat(selected, selected);
        const float rawAsFloat = static_cast<float>(rawArgument4);
        const float ratio = divideFloat(rawAsFloat, twiceSelected);
        float target = ratio;
        const float threshold = f405ab0Float(0x11Cu);
        if (threshold < ratio) {
            float normalization = f405ab0Float(0x114u);
            if (floatFromBits(kRateLimitAF40) < sampleRate)
                normalization = f405ab0Float(0x110u);
            const float scaled = multiplyFloat(twiceSelected, threshold);
            const float numerator = subtractFloat(rawAsFloat, scaled);
            target = addFloat(
                divideFloat(numerator,
                            addFloat(normalization, normalization)),
                threshold);
        }

        const float result = f405600(target, tableCoefficient,
                                     input.rawArgument5);
        const std::uint32_t sampleRateInteger = static_cast<std::uint32_t>(
            truncateFloat(sampleRate));
        // 405DC6 enters the clamp on equal rates; otherwise SIL must be set.
        const bool correctionFlag =
            (sampleRateInteger == input.rawArgument5 || argument12) &&
            tableKey == 1u && rawArgument4 >= 0xFA00u &&
            sampleRate >= floatFromBits(kRateLimitAF3C) &&
            sampleRate <= floatFromBits(kRateLimitAF40) &&
            argument9Signed > 0x20 && !argument11;
        f405e50(record, result, ratio, input.rawArgument5,
                input.rawArgument12, correctionFlag);
    }
}

double finiteSelectorZeroTrigAdapter(double value) noexcept
{
    return finiteSelectorZeroTrig(value);
}

struct alignas(16) PlanStorage {
    std::array<std::uint8_t, kNativePlanBytes> native{};
    float* window{};
    std::int32_t windowCount{};
    bool initialized{};
};

struct ChannelStorage {
    PsychoacousticSfbHeaderView headers[2]{};
    PsychoacousticWindowPlanView plans[2]{};
    bool hasHeader[2]{};
    bool hasPlan[2]{};
};

}  // namespace

struct OwnedPsychoacousticConfiguration {
    alignas(16) std::array<std::uint8_t, kNativeConfigurationBytes> native{};
    void* auxiliary{};
    std::uint32_t channelCount{};
    ChannelStorage channels[2]{};
    PlanStorage plans[4]{};
};

namespace {

void releaseOwnedConfiguration(OwnedPsychoacousticConfiguration* owner) noexcept;

struct OwnerDeleter {
    void operator()(OwnedPsychoacousticConfiguration* owner) const noexcept
    {
        releaseOwnedConfiguration(owner);
    }
};

bool apply4059A0(std::uint8_t* record, PlanStorage& plan,
                 const PsychoacousticSfbHeaderView& header) noexcept
{
    const float rateScale = floatFromBits(kFloat636920);
    const float desired = readFloat(record + 0x08);
    const float lowerLimit = readFloat(record);
    const float sampleRate = readFloat(record + 0x18);
    const float upperLimit = readFloat(record + 0x0C);

    writeU64(plan.native.data() + 0x30, 0);
    writeU32(plan.native.data() + 0x28, kFloat635B7C);
    writeU32(plan.native.data() + 0x2C, kFloat635B7C);

    if (desired != lowerLimit ||
        !(desired <= upperLimit || upperLimit == 0.0f))
        return true;

    const std::uint16_t transformLength = readU16(header.nativeBytes);
    const std::uint16_t bandCount = readU16(header.nativeBytes + 2);
    const float numerator = multiplyFloat(
        static_cast<float>(transformLength), lowerLimit);
    const float denominator = multiplyFloat(sampleRate, rateScale);
    const float normalized = addFloat(
        divideFloat(numerator, denominator), rateScale);
    const std::int32_t targetIndex = truncateFloat(normalized);
    const float target = static_cast<float>(targetIndex);
    if (!(target < static_cast<float>(transformLength)))
        return true;

    std::uint32_t cursor = bandCount;
    std::uint32_t search = bandCount;
    std::uint16_t edge = readU16(
        header.nativeBytes + 2u * (static_cast<std::uint32_t>(bandCount) + 0x36u));
    do {
        --cursor;
        if (!(target < static_cast<float>(edge)) || search <= 1u)
            break;
        edge = readU16(header.nativeBytes +
            2u * (search + 0x35u));
        --search;
    } while (true);

    const std::uint16_t lowerEdge = readU16(
        header.nativeBytes + 2u * (cursor + 0x37u));
    std::int32_t widthOffset = targetIndex - static_cast<std::int32_t>(lowerEdge);
    if (widthOffset < 0)
        widthOffset = 0;
    if (widthOffset <= 0)
        return true;
    if (cursor >= bandCount)
        return false;
    const std::uint16_t bandWidth = readU16(
        header.nativeBytes + 6u + 2u * cursor);
    if (bandWidth == 0)
        return false;

    const float ratio = divideFloat(
        static_cast<float>(widthOffset), static_cast<float>(bandWidth));
    writeU32(plan.native.data() + 0x28, floatBits(ratio));
    writeU32(plan.native.data() + 0x30, cursor);
    writeU32(plan.native.data() + 0x34, 1u);
    return true;
}

bool initialize414790Plan(OwnedPsychoacousticConfiguration* owner,
                          std::uint32_t channelIndex, std::uint16_t blockType,
                          std::uint8_t* record) noexcept
{
    const std::uint32_t planSlot = channelIndex * 2u + (blockType == 2 ? 1u : 0u);
    if (planSlot >= 4u)
        return false;
    PlanStorage& plan = owner->plans[planSlot];
    delete[] plan.window;
    plan = PlanStorage{};

    ChannelStorage& channel = owner->channels[channelIndex];
    const std::uint32_t viewSlot = blockType == 0 ? 0u : 1u;
    PsychoacousticSfbHeaderView& header = channel.headers[viewSlot];
    const float sampleRate = readFloat(record + 0x18);
    if (!selectSfbHeader(sampleRate, blockType, header))
        return false;

    const std::int32_t blockLength = blockType == 0
        ? static_cast<std::int32_t>(2u * kFrameLength)
        : static_cast<std::int32_t>((2u * kFrameLength + 7u) / 8u);
    const std::int32_t transformCount = blockLength >> 1;
    const float firstValue = readFloat(record);
    const float firstSum = addFloat(firstValue, firstValue);
    const float scaledFirst = multiplyFloat(
        firstSum, static_cast<float>(header.transformLength));
    const std::int32_t initialCount = truncateFloat(
        divideFloat(scaledFirst, sampleRate));
    const float lower = readFloat(record);
    const float middle = readFloat(record + 0x08);
    const float difference = subtractFloat(lower, middle);
    const float midpoint = subtractFloat(
        middle, multiplyFloat(difference, floatFromBits(kFloat636920)));
    const float doubledMidpoint = addFloat(midpoint, midpoint);
    const float scaledMidpoint = multiplyFloat(
        doubledMidpoint, static_cast<float>(header.transformLength));
    const std::int32_t middleCount = truncateFloat(
        divideFloat(scaledMidpoint, sampleRate));
    const std::int32_t windowCount = initialCount - middleCount;

    writePointer(plan.native.data(), header.nativeBytes);
    writeU32(plan.native.data() + 0x08,
             static_cast<std::uint32_t>(transformCount));
    writeU32(plan.native.data() + 0x0C,
             static_cast<std::uint32_t>(initialCount));
    writeU32(plan.native.data() + 0x10,
             static_cast<std::uint32_t>(middleCount));
    writeU32(plan.native.data() + 0x18,
             static_cast<std::uint32_t>(windowCount));
    writeU64(plan.native.data() + 0x20, 0);

    if (windowCount > 0) {
        if (static_cast<std::uint32_t>(windowCount) > kMaxPlanWindowCount)
            return false;
        plan.window = new (std::nothrow) float[static_cast<std::size_t>(windowCount)];
        if (plan.window == nullptr)
            return false;
        std::memset(plan.window, 0,
                    static_cast<std::size_t>(windowCount) * sizeof(float));
        plan.windowCount = windowCount;
        writePointer(plan.native.data() + 0x20, plan.window);

        int mutableCount = windowCount;
        const SfbWindowKernelBindings bindings =
            NativeSfbWindowKernelBindings(finiteSelectorZeroTrigAdapter);
        PopulateSfbWindowSegment(&mutableCount, plan.window, bindings);
        for (std::int32_t index = 0; index < windowCount; ++index) {
            if (!finiteFloat(plan.window[index]))
                return false;
        }
    }

    if (!apply4059A0(record, plan, header))
        return false;

    plan.initialized = true;
    channel.hasHeader[viewSlot] = true;
    channel.plans[viewSlot] = {
        &header,
        plan.window,
        static_cast<std::uint32_t>(plan.windowCount),
    };
    channel.hasPlan[viewSlot] = true;
    writePointer(record + (blockType == 0
        ? kNativeLongPlanOffset : kNativeShortPlanOffset), plan.native.data());
    return true;
}

void releaseOwnedConfiguration(OwnedPsychoacousticConfiguration* owner) noexcept
{
    if (owner == nullptr)
        return;
    for (PlanStorage& plan : owner->plans) {
        delete[] plan.window;
        plan.window = nullptr;
    }
    if (owner->auxiliary != nullptr) {
        ::operator delete(owner->auxiliary, std::align_val_t{16});
        owner->auxiliary = nullptr;
    }
    delete owner;
}

bool initializeChannel(OwnedPsychoacousticConfiguration* owner,
                       std::uint32_t channelIndex,
                       const PsychoacousticConfigurationInput& input,
                       float tableCoefficient) noexcept
{
    if (channelIndex >= input.channelCount || channelIndex >= 2u)
        return false;
    std::uint8_t* record = owner->native.data() + kNativeChannelOffset +
        static_cast<std::size_t>(channelIndex) * kNativeChannelStride;
    writeFloat(record + 0x18, input.sampleRate);
    writeU32(record + 0x1C, input.rawArgument4);
    f405ab0(record, input, tableCoefficient);
    if (readFloat(record) == 0.0f)
        return false;
    if (!initialize414790Plan(owner, channelIndex, 0, record))
        return false;
    if (input.rawArgument11 == 0 &&
        !initialize414790Plan(owner, channelIndex, 2, record))
        return false;
    return true;
}

bool addAverageRecords(std::uint8_t* native,
                       const PsychoacousticConfigurationInput& input) noexcept
{
    float sum = 0.0f;
    std::int32_t count = 0;
    for (std::uint32_t index = 0; index < input.selection->elementCount; ++index) {
        const PsychoacousticConfigurationElement& element =
            input.selection->elements[index];
        const std::uint32_t kind = static_cast<std::uint32_t>(element.kind);
        if (kind == 0u) {
            const std::uint8_t* record = native + kNativeChannelOffset +
                static_cast<std::size_t>(element.firstChannel) * kNativeChannelStride;
            sum = addFloat(sum, readFloat(record + 4));
            ++count;
        } else if (kind == 1u) {
            const std::uint8_t* first = native + kNativeChannelOffset +
                static_cast<std::size_t>(element.firstChannel) * kNativeChannelStride;
            const std::uint8_t* second = native + kNativeChannelOffset +
                static_cast<std::size_t>(element.secondChannel) * kNativeChannelStride;
            sum = addFloat(sum, readFloat(first + 4));
            sum = addFloat(sum, readFloat(second + 4));
            count += 2;
        }
    }
    writeFloat(native + kNativeAverageOffset,
               divideFloat(sum, static_cast<float>(count)));
    return true;
}

bool validateInput(const PsychoacousticConfigurationInput& input) noexcept
{
    if (input.frameLength != static_cast<std::int32_t>(kFrameLength) ||
        input.channelCount == 0 || input.channelCount > 2 ||
        input.rawArgument10 < 2 || input.selection == nullptr ||
        input.selection->elementCount == 0 ||
        input.selection->elements == nullptr ||
        input.selection->tableKey > 11u || !finiteFloat(input.sampleRate) ||
        !f405ab0Data().valid)
        return false;

    PsychoacousticSfbHeaderView ignored{};
    if (!selectSfbHeader(input.sampleRate, 0, ignored))
        return false;

    for (std::uint32_t index = 0; index < input.selection->elementCount; ++index) {
        const PsychoacousticConfigurationElement& element =
            input.selection->elements[index];
        switch (element.kind) {
        case PsychoacousticConfigurationElementKind::SingleChannel:
        case PsychoacousticConfigurationElementKind::SingleChannelAlternate:
            if (element.firstChannel >= input.channelCount)
                return false;
            break;
        case PsychoacousticConfigurationElementKind::PairedChannels:
            if (element.firstChannel >= input.channelCount ||
                element.secondChannel >= input.channelCount)
                return false;
            break;
        case PsychoacousticConfigurationElementKind::Marker:
            break;
        default:
            return false;
        }
    }
    return true;
}

}  // namespace

std::int32_t CreateOwnedPsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration** out,
    const PsychoacousticConfigurationInput& input) noexcept
{
    if (out == nullptr)
        return -8;
    *out = nullptr;
    if (!validateInput(input))
        return -6;

    std::unique_ptr<OwnedPsychoacousticConfiguration, OwnerDeleter> owner(
        new (std::nothrow) OwnedPsychoacousticConfiguration{});
    if (!owner)
        return -9;
    owner->channelCount = input.channelCount;
    owner->auxiliary = ::operator new(
        kNativeParameterBytes, std::align_val_t{16}, std::nothrow);
    if (owner->auxiliary == nullptr)
        return -9;
    std::memset(owner->auxiliary, 0, kNativeParameterBytes);
    writePointer(owner->native.data() + 8, owner->auxiliary);

    std::uint32_t markerCount = 0;
    for (std::uint32_t index = 0; index < input.selection->elementCount; ++index) {
        const PsychoacousticConfigurationElement& element =
            input.selection->elements[index];
        const std::uint32_t kind = static_cast<std::uint32_t>(element.kind);
        if (kind == 5u) {
            ++markerCount;
            continue;
        }
        const std::uint32_t coefficientIndex = index - markerCount;
        float tableCoefficient = 0.0f;
        if (!selectCoefficient(input.selection->tableKey, coefficientIndex,
                              tableCoefficient))
            return -6;
        if (kind == 0u || kind == 3u) {
            if (!initializeChannel(owner.get(), element.firstChannel,
                                   input, tableCoefficient))
                return -6;
        } else if (kind == 1u) {
            if (!initializeChannel(owner.get(), element.firstChannel,
                                   input, tableCoefficient) ||
                !initializeChannel(owner.get(), element.secondChannel,
                                   input, tableCoefficient))
                return -6;
        } else {
            return -6;
        }
    }

    if (!addAverageRecords(owner->native.data(), input))
        return -6;
    std::uint32_t rateClass = 0;
    if (input.sampleRate <= floatFromBits(kRateLimitAF18))
        rateClass = (input.sampleRate <= floatFromBits(kRateLimitBFE4)) ? 2u : 1u;
    writeU32(owner->native.data(), rateClass);
    writeU32(owner->native.data() + kNativeTailModeOffset, input.rawArgument10);

    *out = owner.release();
    return 0;
}

void DestroyOwnedPsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration* owner) noexcept
{
    releaseOwnedConfiguration(owner);
}

void* GetNativePsychoacousticParameters(
    OwnedPsychoacousticConfiguration* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->auxiliary;
}

const void* GetNativePsychoacousticParameters(
    const OwnedPsychoacousticConfiguration* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->auxiliary;
}

void* GetNativePsychoacousticConfiguration(
    OwnedPsychoacousticConfiguration* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native.data();
}

const void* GetNativePsychoacousticConfiguration(
    const OwnedPsychoacousticConfiguration* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native.data();
}

void* GetNativePsychoacousticChannelRecord(
    OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex) noexcept
{
    if (owner == nullptr || channelIndex >= owner->channelCount)
        return nullptr;
    return owner->native.data() + kNativeChannelOffset +
        static_cast<std::size_t>(channelIndex) * kNativeChannelStride;
}

const void* GetNativePsychoacousticChannelRecord(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex) noexcept
{
    if (owner == nullptr || channelIndex >= owner->channelCount)
        return nullptr;
    return owner->native.data() + kNativeChannelOffset +
        static_cast<std::size_t>(channelIndex) * kNativeChannelStride;
}

const PsychoacousticSfbHeaderView* GetPsychoacousticChannelSfbHeader(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex, std::uint16_t blockType) noexcept
{
    if (owner == nullptr || channelIndex >= owner->channelCount ||
        (blockType != 0 && blockType != 2))
        return nullptr;
    const std::uint32_t slot = blockType == 0 ? 0u : 1u;
    const ChannelStorage& channel = owner->channels[channelIndex];
    return channel.hasHeader[slot] ? &channel.headers[slot] : nullptr;
}

const PsychoacousticWindowPlanView* GetPsychoacousticChannelWindowPlan(
    const OwnedPsychoacousticConfiguration* owner,
    std::uint32_t channelIndex, std::uint16_t blockType) noexcept
{
    if (owner == nullptr || channelIndex >= owner->channelCount ||
        (blockType != 0 && blockType != 2))
        return nullptr;
    const std::uint32_t slot = blockType == 0 ? 0u : 1u;
    const ChannelStorage& channel = owner->channels[channelIndex];
    return channel.hasPlan[slot] ? &channel.plans[slot] : nullptr;
}

std::uint16_t GetPsychoacousticSfbBandWidth(
    const PsychoacousticSfbHeaderView* view,
    std::uint32_t bandIndex) noexcept
{
    if (view == nullptr || view->nativeBytes == nullptr ||
        bandIndex >= view->bandCount)
        return 0;
    return readU16(view->nativeBytes + 6u + 2u * bandIndex);
}

std::uint16_t GetPsychoacousticSfbBoundary(
    const PsychoacousticSfbHeaderView* view,
    std::uint32_t edgeIndex) noexcept
{
    if (view == nullptr || view->nativeBytes == nullptr ||
        edgeIndex >= view->edgeCount)
        return 0;
    const std::uint32_t offset = 0x6Eu + 2u * edgeIndex;
    if (offset + 2u > view->byteCount)
        return 0;
    return readU16(view->nativeBytes + offset);
}

}  // namespace catb::aac::recovered
