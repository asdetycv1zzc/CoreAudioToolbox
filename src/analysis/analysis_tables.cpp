#include "analysis_tables.h"
#include "analysis_table_capture.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == sizeof(std::uint32_t),
              "captured AAC tables require 32-bit float storage");
static_assert(std::numeric_limits<float>::is_iec559,
              "captured AAC tables require IEEE-754 float storage");

constexpr std::size_t kWindowFloatCount = 2304;
constexpr std::size_t kTransformFloatCount = 1728;
// Includes seven original alignment DWORDs after the 257 active seed values.
constexpr std::size_t kBackendZeroSeedCaptureWords = 264;
constexpr char kDwordLinePrefix[] = "dwords              : ";
constexpr char kDwordCountPrefix[] = "dwords reported     : ";

template <std::size_t N>
struct ParsedCapture {
    std::array<std::uint32_t, N> words{};
    bool valid = false;
};

constexpr int hexDigit(const char value)
{
    if (value >= '0' && value <= '9')
        return value - '0';
    if (value >= 'a' && value <= 'f')
        return value - 'a' + 10;
    if (value >= 'A' && value <= 'F')
        return value - 'A' + 10;
    return -1;
}

constexpr bool matchesAt(const char* const text, const std::size_t textLength,
                         const std::size_t cursor, const char* const token,
                         const std::size_t tokenLength)
{
    if (cursor + tokenLength > textLength)
        return false;
    for (std::size_t i = 0; i < tokenLength; ++i) {
        if (text[cursor + i] != token[i])
            return false;
    }
    return true;
}

constexpr bool parseHexValue(const char* const text, const std::size_t textLength,
                             std::size_t& cursor, const unsigned int digits,
                             std::uint32_t& value)
{
    if (cursor + digits > textLength)
        return false;
    value = 0;
    for (unsigned int i = 0; i < digits; ++i) {
        const int digit = hexDigit(text[cursor++]);
        if (digit < 0)
            return false;
        value = (value << 4) | static_cast<std::uint32_t>(digit);
    }
    return true;
}

constexpr bool parseHexAddress(const char* const text,
                               const std::size_t textLength,
                               std::size_t& cursor,
                               std::uint64_t& value)
{
    constexpr unsigned int addressDigits = 9;
    if (cursor + addressDigits > textLength)
        return false;
    value = 0;
    for (unsigned int i = 0; i < addressDigits; ++i) {
        const int digit = hexDigit(text[cursor++]);
        if (digit < 0)
            return false;
        value = (value << 4) | static_cast<std::uint64_t>(digit);
    }
    return true;
}

constexpr bool skipSpaces(const char* const text, const std::size_t textLength,
                          std::size_t& cursor)
{
    const std::size_t start = cursor;
    while (cursor < textLength && text[cursor] == ' ')
        ++cursor;
    return cursor != start;
}

constexpr bool consumeLineEnding(const char* const text,
                                 const std::size_t textLength,
                                 std::size_t& cursor)
{
    if (cursor < textLength && text[cursor] == '\r')
        ++cursor;
    if (cursor < textLength && text[cursor] == '\n') {
        ++cursor;
        return true;
    }
    return false;
}

template <std::size_t N>
constexpr ParsedCapture<N> parseCapturedDwords(
    const char* const text, const std::size_t textLength)
{
    ParsedCapture<N> result{};
    constexpr std::size_t dwordPrefixLength = sizeof(kDwordLinePrefix) - 1;
    constexpr std::size_t countPrefixLength = sizeof(kDwordCountPrefix) - 1;
    static_assert(N % 8 == 0, "capture rows contain eight DWORD values");

    std::size_t cursor = 0;
    while (cursor + dwordPrefixLength <= textLength &&
           !matchesAt(text, textLength, cursor, kDwordLinePrefix,
                      dwordPrefixLength)) {
        ++cursor;
    }
    if (!matchesAt(text, textLength, cursor, kDwordLinePrefix,
                   dwordPrefixLength))
        return result;

    std::uint64_t firstAddress = 0;
    std::size_t wordIndex = 0;
    for (std::size_t row = 0; row < N / 8; ++row) {
        if (!matchesAt(text, textLength, cursor, kDwordLinePrefix,
                       dwordPrefixLength))
            return result;
        cursor += dwordPrefixLength;

        std::uint64_t address = 0;
        if (!parseHexAddress(text, textLength, cursor, address))
            return result;
        if (row == 0)
            firstAddress = address;
        else if (address != firstAddress + row * 0x20u)
            return result;
        if (!skipSpaces(text, textLength, cursor))
            return result;

        for (unsigned int column = 0; column < 8; ++column) {
            std::uint32_t word = 0;
            if (!parseHexValue(text, textLength, cursor, 8, word))
                return result;
            result.words[wordIndex++] = word;
            if (column != 7 && !skipSpaces(text, textLength, cursor))
                return result;
        }

        if (!consumeLineEnding(text, textLength, cursor))
            return result;
    }

    while (cursor + countPrefixLength <= textLength &&
           !matchesAt(text, textLength, cursor, kDwordCountPrefix,
                      countPrefixLength)) {
        ++cursor;
    }
    if (!matchesAt(text, textLength, cursor, kDwordCountPrefix,
                   countPrefixLength))
        return result;
    cursor += countPrefixLength;

    std::uint32_t reportedCount = 0;
    const std::size_t countStart = cursor;
    while (cursor < textLength && text[cursor] >= '0' && text[cursor] <= '9') {
        reportedCount = reportedCount * 10u +
                        static_cast<std::uint32_t>(text[cursor] - '0');
        ++cursor;
    }
    if (cursor == countStart || reportedCount != N)
        return result;

    result.valid = cursor == textLength || text[cursor] == '\r' ||
                   text[cursor] == '\n';
    return result;
}

constexpr auto kCapturedWindowBits = parseCapturedDwords<kWindowFloatCount>(
    capture::kWindowCaptureLog, sizeof(capture::kWindowCaptureLog) - 1);
constexpr auto kCapturedTransformBits = parseCapturedDwords<kTransformFloatCount>(
    capture::kTransformCaptureLog, sizeof(capture::kTransformCaptureLog) - 1);
constexpr auto kCapturedBackendZeroSeedBits =
    parseCapturedDwords<kBackendZeroSeedCaptureWords>(capture::kBackendZeroSeedCaptureLog,
        sizeof(capture::kBackendZeroSeedCaptureLog) - 1);
static_assert(kCapturedWindowBits.valid,
              "window capture must contain 2304 raw float words");
static_assert(kCapturedTransformBits.valid,
              "transform capture must contain 1728 raw float words");
static_assert(kCapturedBackendZeroSeedBits.valid,
              "backend-zero seed capture must contain 264 raw words");

template <std::size_t N>
std::array<float, N> materializeFloatStorage(
    const std::array<std::uint32_t, N>& bits)
{
    std::array<float, N> values{};
    for (std::size_t i = 0; i < N; ++i)
        std::memcpy(&values[i], &bits[i], sizeof(bits[i]));
    return values;
}

alignas(16) std::array<float, kWindowFloatCount>& windowStorage()
{
    alignas(16) static std::array<float, kWindowFloatCount> storage =
        materializeFloatStorage(kCapturedWindowBits.words);
    return storage;
}

alignas(16) std::array<float, kTransformFloatCount>& transformStorage()
{
    alignas(16) static std::array<float, kTransformFloatCount> storage =
        materializeFloatStorage(kCapturedTransformBits.words);
    return storage;
}

std::array<float, kBackendZeroSeedCaptureWords>& backendZeroSeedStorage()
{
    alignas(16) static std::array<float, kBackendZeroSeedCaptureWords> storage =
        materializeFloatStorage(kCapturedBackendZeroSeedBits.words);
    return storage;
}

constexpr std::uint32_t kWindow1024Shape0Offset = 0;
constexpr std::uint32_t kWindow128Shape0Offset = 1024;
constexpr std::uint32_t kWindow1024Shape1Offset = 1152;
constexpr std::uint32_t kWindow128Shape1Offset = 2176;

constexpr std::uint32_t kTransform1024Offset = 0;
constexpr std::uint32_t kTransform128Offset = 1024;
constexpr std::uint32_t kTransform256Offset = 1152;
constexpr std::uint32_t kTransform320Offset = 1408;

float* mutableView(const float* const data)
{
    return const_cast<float*>(data);
}

void storeDescriptorTable(AnalysisTransformDescriptor* const descriptor,
                          const float* const table)
{
    auto* const bytes = reinterpret_cast<std::uint8_t*>(descriptor);
    std::memcpy(bytes + 0x20, &table, sizeof(table));
}

}  // namespace

const float* NativeAnalysisWindowCoefficients(
    const std::uint32_t shape, const std::uint32_t sampleCount) noexcept
{
    if (shape == 0) {
        if (sampleCount == 1024)
            return windowStorage().data() + kWindow1024Shape0Offset;
        if (sampleCount == 128)
            return windowStorage().data() + kWindow128Shape0Offset;
    } else if (shape == 1) {
        if (sampleCount == 1024)
            return windowStorage().data() + kWindow1024Shape1Offset;
        if (sampleCount == 128)
            return windowStorage().data() + kWindow128Shape1Offset;
    }
    return nullptr;
}

const float* NativeAnalysisTransformCoefficients(
    const std::uint32_t sampleCount) noexcept
{
    switch (sampleCount) {
    case 1024:
        return transformStorage().data() + kTransform1024Offset;
    case 128:
        return transformStorage().data() + kTransform128Offset;
    case 256:
        return transformStorage().data() + kTransform256Offset;
    case 320:
        return transformStorage().data() + kTransform320Offset;
    default:
        return nullptr;
    }
}

const float* NativeBackendZeroStageSeed() noexcept
{
    return backendZeroSeedStorage().data();
}

bool BindNativeAnalysisTables(AnalysisWindowState* const state) noexcept
{
    if (state == nullptr)
        return false;

    const std::uint32_t fullCount = state->fullTransform.sampleCount;
    const std::uint32_t segmentCount = state->segmentTransform.sampleCount;
    const float* const shape0Full = NativeAnalysisWindowCoefficients(0, fullCount);
    const float* const shape0Segment =
        NativeAnalysisWindowCoefficients(0, segmentCount);
    const float* const shape1Full = NativeAnalysisWindowCoefficients(1, fullCount);
    const float* const shape1Segment =
        NativeAnalysisWindowCoefficients(1, segmentCount);
    const float* const fullTransform =
        NativeAnalysisTransformCoefficients(fullCount);
    const float* const segmentTransform =
        NativeAnalysisTransformCoefficients(segmentCount);

    if (shape0Full == nullptr || shape0Segment == nullptr ||
        shape1Full == nullptr || shape1Segment == nullptr ||
        fullTransform == nullptr || segmentTransform == nullptr) {
        return false;
    }

    state->shapes[0].full = mutableView(shape0Full);
    state->shapes[0].segment = mutableView(shape0Segment);
    state->shapes[1].full = mutableView(shape1Full);
    state->shapes[1].segment = mutableView(shape1Segment);
    storeDescriptorTable(&state->fullTransform, fullTransform);
    storeDescriptorTable(&state->segmentTransform, segmentTransform);
    return true;
}

}  // namespace catb::aac::recovered
