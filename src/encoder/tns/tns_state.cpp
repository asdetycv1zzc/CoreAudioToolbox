#include "tns_state.h"

#include "psychoacoustic_native_data.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <immintrin.h>  // Retained CPU-specific dependency.
#include <new>

namespace catb::aac::recovered {

struct OwnedTnsChannelState {
    unsigned char* native = nullptr;
    void* longParameters = nullptr;
    void* shortParameters = nullptr;
    void* setup = nullptr;
};

namespace {

constexpr std::size_t kAlignment = 16;
constexpr char kNativeSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs"
    "\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\tns_enc.c";

// 18063C580 and 18063C5D0, 0x48 bytes each; copied without float conversion.
constexpr std::uint32_t kLongParameterWords[18] = {
    0x0000000Cu, 0x3FB47AE1u, 0x40200000u, 0x000009C4u,
    0x00003E80u, 0x000004FBu, 0x000004FBu, 0u, 0u,
    0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u};
constexpr std::uint32_t kShortParameterWords[18] = {
    0x00000007u, 0x3FB47AE1u, 0x40200000u, 0x00000EA6u,
    0x00003E80u, 0x00000ABEu, 0u, 0u, 0u,
    0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u, 0u};

// Actual 7F8B00/10/20 descriptor targets 63C430/63C4C0/63C500.
constexpr TnsChannelBandLimitRecord kLongFrameBandLimits[] = {
    {96000, 31, 9}, {88200, 31, 9}, {64000, 34, 10},
    {48000, 40, 14}, {44100, 42, 14}, {32000, 51, 14},
    {24000, 46, 14}, {22050, 46, 14}, {16000, 42, 14},
    {12000, 42, 14}, {11025, 42, 14}, {8000, 39, 14}};
constexpr TnsChannelBandLimitRecord kHalfFrameBandLimits[] = {
    {48000, 31, 0}, {44100, 32, 0}, {32000, 37, 0},
    {24000, 31, 0}, {22050, 31, 0}};
constexpr TnsChannelBandLimitRecord kAlternateFrameBandLimits[] = {
    {48000, 31, 0}, {44100, 32, 0}, {32000, 37, 0},
    {24000, 30, 0}, {22050, 30, 0}};
constexpr TnsChannelBandLimitTable kBandLimitTables[] = {
    {1024, 12, kLongFrameBandLimits},
    {512, 5, kHalfFrameBandLimits},
    {480, 5, kAlternateFrameBandLimits}};
const TnsChannelStaticData kStaticData = {
    kLongParameterWords, kShortParameterWords, 18,
    kBandLimitTables, 3};

struct TnsWindowStorage {
    unsigned char metadata[0x80];
    float reflection[12];
    float polynomial[12];
};

struct TnsChannelStorage {
    unsigned char metadata[0x10];
    TnsWindowStorage windows[kTnsChannelMaximumWindows];
    void* longParameters;
    void* shortParameters;
    void* setup;
    float longWeights[13];
    float shortWeights[13];
    float outputWeights[kTnsChannelMaximumWindows][115];
};

static_assert(sizeof(TnsWindowStorage) == kTnsChannelWindowStride);
static_assert(offsetof(TnsWindowStorage, reflection) == 0x80);
static_assert(offsetof(TnsWindowStorage, polynomial) == 0xB0);
static_assert(offsetof(TnsChannelStorage, windows) == kTnsChannelWindowOffset);
static_assert(offsetof(TnsChannelStorage, longParameters) == 0x710);
static_assert(offsetof(TnsChannelStorage, longWeights) == 0x728);
static_assert(offsetof(TnsChannelStorage, shortWeights) == 0x75C);
static_assert(offsetof(TnsChannelStorage, outputWeights) == 0x790);
static_assert(sizeof(TnsChannelStorage) == kTnsChannelNativeBytes);

struct SetupRange {
    std::uint32_t firstBitRate;
    std::uint32_t lastBitRate;
    std::uint32_t words[2][3];
};

// 418070's six descriptors at 6424E0 and twelve records at 642420..6424DC.
constexpr SetupRange kSetupRanges[] = {
    {4000, 12000,
     {{0x00010001u, 0x3F19999Au, 0x3F19999Au},
      {0x00010001u, 0x3F19999Au, 0x3F19999Au}}},
    {12001, 17999,
     {{0x00010001u, 0x3F19999Au, 0x3F19999Au},
      {0x00010001u, 0x3F19999Au, 0x3F19999Au}}},
    {18000, 28000,
     {{0x00010001u, 0x3F000000u, 0x3F000000u},
      {0x00010001u, 0x3F000000u, 0x3F000000u}}},
    {28001, 36000,
     {{0x00030001u, 0x3F4CCCCDu, 0x3E99999Au},
      {0x00030001u, 0x3F000000u, 0x3E99999Au}}},
    {36001, 52000,
     {{0x00030001u, 0x3F000000u, 0x3DCCCCCDu},
      {0x00030001u, 0x3F000000u, 0x3DCCCCCDu}}},
    {52001, 320000,
     {{0x00030001u, 0x3E99999Au, 0x3DCCCCCDu},
      {0x00030001u, 0x3E99999Au, 0x3DCCCCCDu}}}};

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

std::uint64_t doubleBits(double value) noexcept
{
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

float fromInt(std::int32_t value) noexcept
{
    /* Retained SSE integer conversion:
    return _mm_cvtss_f32(_mm_cvtepi32_ps(_mm_cvtsi32_si128(value)));
    */
    return static_cast<float>(value);
}

float multiplyFloat(float first, float second) noexcept
{
    /* Retained SSE scalar multiply. */
    return detail::MultiplyFloat32(first, second);
}

float divideFloat(float first, float second) noexcept
{
    /* Retained SSE scalar divide. */
    return detail::DivideFloat32(first, second);
}

float addFloat(float first, float second) noexcept
{
    /* Retained SSE scalar add. */
    return detail::AddFloat32(first, second);
}

void* allocate(std::size_t bytes) noexcept
{
    return ::operator new(bytes, std::align_val_t{kAlignment}, std::nothrow);
}

void release(void* allocation) noexcept
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

void destroy(OwnedTnsChannelState* owner) noexcept
{
    if (owner == nullptr)
        return;
    release(owner->shortParameters);
    release(owner->longParameters);
    release(owner->setup);
    release(owner->native);
    delete owner;
}

void* makeError(const TnsChannelStateParameters& parameters,
                const char* message) noexcept
{
    return parameters.createError(kNativeSource, 0x170, nullptr, "%s", message);
}

bool skipsShortConfiguration(std::int32_t profile) noexcept
{
    return profile == 0x17 || profile == 0x27;
}

const SetupRange* findSetupRange(std::int32_t bitRate) noexcept
{
    const std::uint32_t key = static_cast<std::uint32_t>(bitRate);
    for (const SetupRange& range : kSetupRanges)
        if (range.firstBitRate <= key && key <= range.lastBitRate)
            return &range;
    return nullptr;
}

// 411EF0: use the native half-up sample position, then choose its nearest SFB
// boundary; an equal distance chooses the lower boundary.
std::int32_t mapBand(float frequency, float sampleRate,
                     const PamModelBandTableView& bands) noexcept
{
    const std::int32_t bandCount = bands.edgeCount;
    const float ratio = divideFloat(frequency, sampleRate);
    const float scaled = multiplyFloat(
        addFloat(ratio, ratio), fromInt(bands.edges[bandCount]));
    // Retained CVTTSS2SI conversion; scalar truncation is used instead.
    const std::int32_t line = detail::TruncateFloatToInt32(
        addFloat(scaled, floatFromBits(0x3F000000u)));
    if (static_cast<std::int32_t>(bands.edges[bandCount]) <= line)
        return bandCount;
    std::int32_t index = 0;
    for (std::int32_t position = 0; position < bandCount; ++position) {
        if (line < static_cast<std::int32_t>(bands.edges[index + 1]))
            break;
        ++index;
    }
    return line - static_cast<std::int32_t>(bands.edges[index]) <=
        static_cast<std::int32_t>(bands.edges[index + 1]) - line
        ? index : index + 1;
}

// 727FE0's complete 64-double grid. The independently captured 861D00 grid
// has exactly these mantissas, with the exponent field cleared.
constexpr std::uint32_t kExpGridWords[] = {
    0x00000000u, 0x3ff00000u, 0x3e778061u, 0x3ff02c9au, 0xd3158574u, 0x3ff059b0u, 0x18759bc8u, 0x3ff08745u,
    0x6cf9890fu, 0x3ff0b558u, 0x32d3d1a2u, 0x3ff0e3ecu, 0xd0125b51u, 0x3ff11301u, 0xaea92de0u, 0x3ff1429au,
    0x3c7d517bu, 0x3ff172b8u, 0xeb6fcb75u, 0x3ff1a35bu, 0x3168b9aau, 0x3ff1d487u, 0x88628cd6u, 0x3ff2063bu,
    0x6e756238u, 0x3ff2387au, 0x65e27cddu, 0x3ff26b45u, 0xf51fdee1u, 0x3ff29e9du, 0xa6e4030bu, 0x3ff2d285u,
    0x0a31b715u, 0x3ff306feu, 0xb26416ffu, 0x3ff33c08u, 0x373aa9cbu, 0x3ff371a7u, 0x34e59ff7u, 0x3ff3a7dbu,
    0x4c123422u, 0x3ff3dea6u, 0x21f72e2au, 0x3ff4160au, 0x6061892du, 0x3ff44e08u, 0xb5c13cd0u, 0x3ff486a2u,
    0xd5362a27u, 0x3ff4bfdau, 0x769d2ca7u, 0x3ff4f9b2u, 0x569d4f82u, 0x3ff5342bu, 0x36b527dau, 0x3ff56f47u,
    0xdd485429u, 0x3ff5ab07u, 0x15ad2148u, 0x3ff5e76fu, 0xb03a5585u, 0x3ff6247eu, 0x82552225u, 0x3ff66238u,
    0x667f3bcdu, 0x3ff6a09eu, 0x3c651a2fu, 0x3ff6dfb2u, 0xe8ec5f74u, 0x3ff71f75u, 0x564267c9u, 0x3ff75febu,
    0x73eb0187u, 0x3ff7a114u, 0x36cf4e62u, 0x3ff7e2f3u, 0x994cce13u, 0x3ff82589u, 0x9b4492edu, 0x3ff868d9u,
    0x422aa0dbu, 0x3ff8ace5u, 0x99157736u, 0x3ff8f1aeu, 0xb0cdc5e5u, 0x3ff93737u, 0x9fde4e50u, 0x3ff97d82u,
    0x82a3f090u, 0x3ff9c491u, 0x7b5de565u, 0x3ffa0c66u, 0xb23e255du, 0x3ffa5503u, 0x5579fdbfu, 0x3ffa9e6bu,
    0x995ad3adu, 0x3ffae89fu, 0xb84f15fbu, 0x3ffb33a2u, 0xf2fb5e47u, 0x3ffb7f76u, 0x904bc1d2u, 0x3ffbcc1eu,
    0xdd85529cu, 0x3ffc199bu, 0x2e57d14bu, 0x3ffc67f1u, 0xdcef9069u, 0x3ffcb720u, 0x4a07897cu, 0x3ffd072du,
    0xdcfba487u, 0x3ffd5818u, 0x03db3285u, 0x3ffda9e6u, 0x337b9b5fu, 0x3ffdfc97u, 0xe78b3ff6u, 0x3ffe502eu,
    0xa2a490dau, 0x3ffea4afu, 0xee615a27u, 0x3ffefa1bu, 0x5b6e4540u, 0x3fff5076u, 0x819e90d8u, 0x3fffa7c1u};

// Complete native 7283E0 low parts. Native 7281E0 high parts equal the
// corresponding grid word with its bottom 28 bits cleared, exactly as captured.
constexpr std::uint32_t kExpLowWords[] = {
    0x00000000u, 0x00000000u, 0xc1dcdef9u, 0x3e6cef00u, 0xa1d73e2au, 0x3e48ac2bu, 0x901186beu, 0x3e60eb37u,
    0x1ec53172u, 0x3e69f312u, 0x10103a17u, 0x3e469e8du, 0xa4ebbf1au, 0x3df25b50u, 0xbf668203u, 0x3e6d525bu,
    0xf5b9bef9u, 0x3e68faa2u, 0xea796d31u, 0x3e66df96u, 0xa7805b80u, 0x3e368b9au, 0xac771dd6u, 0x3e60c519u,
    0x70cd83f5u, 0x3e6ceac4u, 0x7495e99cu, 0x3e5789f3u, 0x84b09745u, 0x3e547f7bu, 0x2d002475u, 0x3e5b900cu,
    0x2a5bd1abu, 0x3e64636eu, 0xfa64e430u, 0x3e4320b7u, 0x2a9c5154u, 0x3e5ceaa7u, 0xdba86f24u, 0x3e53967fu,
    0x446b6824u, 0x3e682468u, 0x9f84325bu, 0x3e3f72e2u, 0x40c4dbd0u, 0x3e18624bu, 0x404f068eu, 0x3e5704f3u,
    0x9c750e5eu, 0x3e54d8a8u, 0x9ab4cf62u, 0x3e5a74b2u, 0x077c2a0fu, 0x3e5a753eu, 0x699bb2c0u, 0x3e5ad49fu,
    0x52b19260u, 0x3e6a90a8u, 0x21ba6f93u, 0x3e56b485u, 0x58f87d03u, 0x3e0d2ac2u, 0x24893ecfu, 0x3e42a911u,
    0x32422cbeu, 0x3e59fcefu, 0x5de441c5u, 0x3e68ca34u, 0xe7ba46e1u, 0x3e61d8beu, 0x22fdba6au, 0x3e59099fu,
    0x36bea881u, 0x3e4f580cu, 0x8841740au, 0x3e5b3d39u, 0x25159f11u, 0x3e62999cu, 0xd901c83bu, 0x3e668925u,
    0xdadd3e2au, 0x3e415506u, 0x6c57304eu, 0x3e622aeeu, 0x9e8a0387u, 0x3e29b8bcu, 0x9f173d24u, 0x3e6fbc9cu,
    0x80e3e235u, 0x3e451f84u, 0xc96535b5u, 0x3e66bbcau, 0xe45a1224u, 0x3e41f12au, 0xfd0fac90u, 0x3e55e7f6u,
    0x5abd0e69u, 0x3e62b5a7u, 0xf5ed7fa1u, 0x3e609e2bu, 0x37553d84u, 0x3e47daf2u, 0x891ee83du, 0x3e12f074u,
    0x38444196u, 0x3e6b0aa5u, 0x9694426fu, 0x3e6cafa2u, 0xd22a0797u, 0x3e69df20u, 0xf71a1e45u, 0x3e640f12u,
    0x0e4bb40bu, 0x3e69f749u, 0x2b84600du, 0x3e4ed994u, 0xf5cb4656u, 0x3e4bdcdau, 0xd89cf44cu, 0x3e5e2cffu,
    0xcc2c7b9du, 0x3e452486u, 0x4eee3fa4u, 0x3e6cc2b4u, 0x80ce9f09u, 0x3e66dc8au, 0x82e90a7eu, 0x3e39e90du};
static_assert(sizeof(kExpGridWords) / sizeof(kExpGridWords[0]) == 128);
static_assert(sizeof(kExpLowWords) / sizeof(kExpLowWords[0]) == 128);

std::uint64_t gridBits(const std::uint32_t* words, std::uint32_t index) noexcept
{
    return words[index * 2u] |
        (static_cast<std::uint64_t>(words[index * 2u + 1u]) << 32);
}

#if 0  // Retained x86 packed-double exponential implementation.
__m128d repeatedDouble(std::uint64_t bits) noexcept
{
    return _mm_set1_pd(doubleFromBits(bits));
}

// Genuine 5F7F60 runtime-zero paired-double path. Every admitted preweight
// argument has magnitude below 360, so both native 0x4086 high-word gates take
// the normal branch. Preserve packed reduction, PADDD, polynomial and scaling.
__m128d evaluatePairExp(__m128d input) noexcept
{
    const __m128d bias = repeatedDouble(0xC338000000000000ULL);
    const __m128d encoded = _mm_sub_pd(
        _mm_mul_pd(repeatedDouble(0x40571547652B82FEULL), input), bias);
    const __m128d count = _mm_add_pd(bias, encoded);
    const __m128d tail = _mm_mul_pd(count, repeatedDouble(0x3D8A39EF35793C76ULL));
    const __m128d head = _mm_sub_pd(input,
        _mm_mul_pd(repeatedDouble(0x3F862E42FEE00000ULL), count));
    const __m128d reduced = _mm_sub_pd(head, tail);
    const __m128d squared = _mm_mul_pd(reduced, reduced);
    __m128d first = _mm_add_pd(
        _mm_mul_pd(repeatedDouble(0x3FA555594C77FF02ULL), squared),
        repeatedDouble(0x3FDFFFFFFFFF62DCULL));
    first = _mm_add_pd(_mm_mul_pd(squared, first), reduced);
    __m128d second = _mm_add_pd(
        _mm_mul_pd(repeatedDouble(0x3F81111001A21E3AULL), squared),
        repeatedDouble(0x3FC555555555E58EULL));
    second = _mm_mul_pd(_mm_mul_pd(second, squared), reduced);
    const __m128d polynomial = _mm_add_pd(_mm_add_pd(first, second),
        repeatedDouble(0x3FF0000000000000ULL));
    const __m128i encodedBits = _mm_castpd_si128(encoded);
    const std::uint32_t firstIndex =
        static_cast<std::uint32_t>(_mm_cvtsi128_si32(encodedBits)) & 63u;
    const std::uint32_t secondIndex = static_cast<std::uint32_t>(
        _mm_cvtsi128_si32(_mm_srli_si128(encodedBits, 8))) & 63u;
    const __m128i mantissas = _mm_set_epi64x(
        static_cast<long long>(gridBits(kExpGridWords, secondIndex) & 0x000FFFFFFFFFFFFFULL),
        static_cast<long long>(gridBits(kExpGridWords, firstIndex) & 0x000FFFFFFFFFFFFFULL));
    const __m128i adjusted = _mm_add_epi32(
        encodedBits, _mm_set_epi32(0, 0xFFC0, 0, 0xFFC0));
    const __m128i exponents = _mm_slli_epi64(_mm_srli_epi64(adjusted, 6), 52);
    return _mm_mul_pd(polynomial, _mm_castsi128_pd(_mm_or_si128(exponents, mantissas)));
}
#endif

// Ordinary scalar spelling of the native independent-lane polynomial.
double evaluatePairExpScalar(double input) noexcept
{
    const double bias = doubleFromBits(0xC338000000000000ULL);
    const double encoded = detail::SubtractFloat64(
        detail::MultiplyFloat64(doubleFromBits(0x40571547652B82FEULL), input), bias);
    const double count = detail::AddFloat64(bias, encoded);
    const double tail = detail::MultiplyFloat64(count, doubleFromBits(0x3D8A39EF35793C76ULL));
    const double head = detail::SubtractFloat64(input,
        detail::MultiplyFloat64(doubleFromBits(0x3F862E42FEE00000ULL), count));
    const double reduced = detail::SubtractFloat64(head, tail);
    const double squared = detail::MultiplyFloat64(reduced, reduced);
    double first = detail::AddFloat64(
        detail::MultiplyFloat64(doubleFromBits(0x3FA555594C77FF02ULL), squared),
        doubleFromBits(0x3FDFFFFFFFFF62DCULL));
    first = detail::AddFloat64(detail::MultiplyFloat64(squared, first), reduced);
    double second = detail::AddFloat64(
        detail::MultiplyFloat64(doubleFromBits(0x3F81111001A21E3AULL), squared),
        doubleFromBits(0x3FC555555555E58EULL));
    second = detail::MultiplyFloat64(
        detail::MultiplyFloat64(second, squared), reduced);
    const double polynomial = detail::AddFloat64(
        detail::AddFloat64(first, second), doubleFromBits(0x3FF0000000000000ULL));
    const std::uint64_t encodedBits = doubleBits(encoded);
    const std::uint32_t index = static_cast<std::uint32_t>(encodedBits) & 63u;
    const std::uint64_t adjusted = encodedBits + 0x000000000000FFC0ULL;
    const std::uint64_t exponentBits = (adjusted >> 6) << 52;
    const std::uint64_t mantissaBits = gridBits(kExpGridWords, index) &
                                       0x000FFFFFFFFFFFFFULL;
    const double scale = doubleFromBits(exponentBits | mantissaBits);
    return detail::MultiplyFloat64(polynomial, scale);
}

// Original 602520 SSE scalar tail. The admitted negative arguments are normal
// and far inside its underflow threshold; no CRT exceptional handler is used.
#if 0  // Retained SSE scalar exponential implementation.
double evaluateScalarExp(double input) noexcept
{
    if ((doubleBits(input) & 0x7FFFFFFFFFFFFFFFULL) <= 0x3E50000000000000ULL)
        return _mm_cvtsd_f64(_mm_add_sd(_mm_set_sd(input),
            _mm_set_sd(doubleFromBits(0x3FF0000000000000ULL))));
    const __m128d scaled = _mm_mul_sd(_mm_set_sd(input),
        _mm_set_sd(doubleFromBits(0x40571547652B82FEULL)));
    const __m128i converted = _mm_cvttpd_epi32(scaled);
    const std::int32_t integer = _mm_cvtsi128_si32(converted);
    const __m128d count = _mm_cvtepi32_pd(converted);
    const __m128d high = _mm_mul_sd(count,
        _mm_set_sd(doubleFromBits(0xBF862E42FEFA0000ULL)));
    const __m128d low = _mm_mul_sd(count,
        _mm_set_sd(doubleFromBits(0xBD1CF79ABC9E3B39ULL)));
    const __m128d reduced = _mm_add_sd(low, _mm_add_sd(_mm_set_sd(input), high));
    __m128d third = _mm_mul_sd(
        _mm_set_sd(doubleFromBits(0x3F56C16C16C16C17ULL)), reduced);
    __m128d first = _mm_mul_sd(
        _mm_set_sd(doubleFromBits(0x3FC5555555555555ULL)), reduced);
    third = _mm_add_sd(third,
        _mm_set_sd(doubleFromBits(0x3F81111111111111ULL)));
    const __m128d squared = _mm_mul_sd(reduced, reduced);
    first = _mm_add_sd(first,
        _mm_set_sd(doubleFromBits(0x3FE0000000000000ULL)));
    const __m128d fourth = _mm_mul_sd(squared, squared);
    third = _mm_mul_sd(third, reduced);
    first = _mm_mul_sd(first, squared);
    third = _mm_add_sd(third,
        _mm_set_sd(doubleFromBits(0x3FA5555555555555ULL)));
    first = _mm_add_sd(first, reduced);
    third = _mm_mul_sd(third, fourth);
    __m128d result = _mm_add_sd(first, third);
    const std::uint32_t index = static_cast<std::uint32_t>(integer) & 63u;
    const std::uint64_t baseBits = gridBits(kExpGridWords, index);
    result = _mm_mul_sd(result, _mm_set_sd(doubleFromBits(baseBits)));
    result = _mm_add_sd(result, _mm_set_sd(doubleFromBits(gridBits(kExpLowWords, index))));
    result = _mm_add_sd(result,
        _mm_set_sd(doubleFromBits(baseBits & 0xFFFFFFFFF0000000ULL)));
    const std::int32_t exponent = integer >> 6;
    const std::uint64_t exponentBits =
        static_cast<std::uint64_t>(static_cast<std::int64_t>(exponent)) << 52;
    return doubleFromBits(doubleBits(_mm_cvtsd_f64(result)) + exponentBits);
}
#endif

double evaluateScalarExp(double input) noexcept
{
    if ((doubleBits(input) & 0x7FFFFFFFFFFFFFFFULL) <= 0x3E50000000000000ULL)
        return detail::AddFloat64(input, doubleFromBits(0x3FF0000000000000ULL));
    const double scaled = detail::MultiplyFloat64(
        input, doubleFromBits(0x40571547652B82FEULL));
    const std::int32_t integer = detail::TruncateDoubleToInt32(scaled);
    const double count = static_cast<double>(integer);
    const double high = detail::MultiplyFloat64(
        count, doubleFromBits(0xBF862E42FEFA0000ULL));
    const double low = detail::MultiplyFloat64(
        count, doubleFromBits(0xBD1CF79ABC9E3B39ULL));
    const double reduced = detail::AddFloat64(
        low, detail::AddFloat64(input, high));
    double third = detail::MultiplyFloat64(
        doubleFromBits(0x3F56C16C16C16C17ULL), reduced);
    double first = detail::MultiplyFloat64(
        doubleFromBits(0x3FC5555555555555ULL), reduced);
    third = detail::AddFloat64(third, doubleFromBits(0x3F81111111111111ULL));
    const double squared = detail::MultiplyFloat64(reduced, reduced);
    first = detail::AddFloat64(first, doubleFromBits(0x3FE0000000000000ULL));
    const double fourth = detail::MultiplyFloat64(squared, squared);
    third = detail::MultiplyFloat64(third, reduced);
    first = detail::MultiplyFloat64(first, squared);
    third = detail::AddFloat64(third, doubleFromBits(0x3FA5555555555555ULL));
    first = detail::AddFloat64(first, reduced);
    third = detail::MultiplyFloat64(third, fourth);
    double result = detail::AddFloat64(first, third);
    const std::uint32_t index = static_cast<std::uint32_t>(integer) & 63u;
    const std::uint64_t baseBits = gridBits(kExpGridWords, index);
    result = detail::MultiplyFloat64(result, doubleFromBits(baseBits));
    result = detail::AddFloat64(result, doubleFromBits(gridBits(kExpLowWords, index)));
    result = detail::AddFloat64(result,
        doubleFromBits(baseBits & 0xFFFFFFFFF0000000ULL));
    const std::int32_t exponent = integer >> 6;
    const std::uint64_t exponentBits =
        static_cast<std::uint64_t>(static_cast<std::int64_t>(exponent)) << 52;
    return doubleFromBits(doubleBits(result) + exponentBits);
}

// 400010, always thirteen weights at its actual 400900 call sites. The twelve
// paired entries and scalar tail retain distinct native exponential kernels.
#if 0  // Retained SSE2 paired preweight construction.
void configurePreweights(void* destination, std::int32_t sampleRate,
                          std::int32_t transformLength, float setting) noexcept
{
    float scale = multiplyFloat(fromInt(sampleRate), floatFromBits(0x40490FDBu));
    scale = multiplyFloat(scale, floatFromBits(0x3A83126Fu));
    scale = multiplyFloat(scale, setting);
    scale = divideFloat(scale, fromInt(transformLength));
    scale = multiplyFloat(scale, multiplyFloat(scale, floatFromBits(0xBF000000u)));
    const __m128d scalePair = _mm_set1_pd(static_cast<double>(scale));
    const __m128d halfPair = _mm_set1_pd(doubleFromBits(0x3FE0000000000000ULL));
    for (std::int32_t index = 0; index < 12; index += 2) {
        const __m128i indices = _mm_set_epi32(0, 0, index + 1, index);
        const __m128d position = _mm_add_pd(_mm_cvtepi32_pd(indices), halfPair);
        const __m128d argument = _mm_mul_pd(_mm_mul_pd(position, scalePair), position);
        const __m128 packed = _mm_cvtpd_ps(evaluatePairExp(argument));
        store(destination, static_cast<std::size_t>(index) * 4u,
              static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm_castps_si128(packed))));
    }
    const __m128d position = _mm_set_sd(12.5);
    const __m128d argument = _mm_mul_sd(
        _mm_mul_sd(position, scalePair), position);
    const __m128 converted = _mm_cvtsd_ss(
        _mm_setzero_ps(), _mm_set_sd(evaluateScalarExp(_mm_cvtsd_f64(argument))));
    store(destination, 12u * 4u, _mm_cvtss_f32(converted));
}
#endif

void configurePreweights(void* destination, std::int32_t sampleRate,
                         std::int32_t transformLength, float setting) noexcept
{
    float scale = multiplyFloat(fromInt(sampleRate), floatFromBits(0x40490FDBu));
    scale = multiplyFloat(scale, floatFromBits(0x3A83126Fu));
    scale = multiplyFloat(scale, setting);
    scale = divideFloat(scale, fromInt(transformLength));
    scale = multiplyFloat(scale, multiplyFloat(scale, floatFromBits(0xBF000000u)));
    for (std::int32_t index = 0; index < 12; ++index) {
        const double position = detail::AddFloat64(static_cast<double>(index), 0.5);
        const double argument = detail::MultiplyFloat64(
            detail::MultiplyFloat64(position, static_cast<double>(scale)), position);
        store(destination, static_cast<std::size_t>(index) * 4u,
              static_cast<float>(evaluatePairExpScalar(argument)));
    }
    const double position = 12.5;
    const double argument = detail::MultiplyFloat64(
        detail::MultiplyFloat64(position, static_cast<double>(scale)), position);
    store(destination, 12u * 4u, static_cast<float>(evaluateScalarExp(argument)));
}

void configureBandParameters(void* parameters, float sampleRate,
                              std::int32_t selection,
                              const PamModelBandTableView& bands) noexcept
{
    for (std::size_t field = 0x0C; field <= 0x18; field += 4)
        store(parameters, field + 0x10,
              mapBand(fromInt(load<std::int32_t>(parameters, field)), sampleRate, bands));
    store(parameters, 0x2C, static_cast<std::uint32_t>(bands.edgeCount));
    const std::int32_t index = selection != -1 ? selection : bands.edgeCount;
    const float scaledRate = multiplyFloat(sampleRate, floatFromBits(0x3F000000u));
    const float frequency = divideFloat(
        multiplyFloat(fromInt(bands.edges[index]), scaledRate),
        fromInt(bands.edges[bands.edgeCount]));
    store(parameters, 0x3C, mapBand(frequency, sampleRate, bands));
    store(parameters, 0x40,
          mapBand(floatFromBits(0x45228000u), sampleRate, bands));
}

void initializeState(OwnedTnsChannelState* owner,
                      const TnsChannelStateParameters& parameters,
                      std::int32_t sampleRate, const SetupRange& setup,
                      const PamModelBandTableView& longBands,
                      const PamModelBandTableView* shortBands) noexcept
{
    unsigned char* const state = owner->native;
    store(state, 0x00, std::uint8_t{0});
    for (std::size_t index = 0; index < kTnsChannelMaximumWindows; ++index)
        store(state, 0x14u + index * kTnsChannelWindowStride, std::uint32_t{0});
    std::memcpy(owner->longParameters, kLongParameterWords, kTnsChannelParameterBytes);
    std::memcpy(owner->shortParameters, kShortParameterWords, kTnsChannelParameterBytes);
    store(state, 0x04, std::int32_t{-1});
    store(state, 0x08, std::int32_t{-1});
    for (const TnsChannelBandLimitTable& table : kBandLimitTables) {
        if (parameters.frameLength != table.frameLength)
            continue;
        for (std::uint32_t index = 0; index < table.recordCount; ++index) {
            const TnsChannelBandLimitRecord& record = table.records[index];
            if (sampleRate != record.sampleRate)
                continue;
            store(state, 0x04, record.longBandLimit);
            store(state, 0x08, record.shortBandLimit);
            break;
        }
    }

    // 418070(layoutWord0, bitRate, setup): 0 selects the first record and
    // 1..10 selects the second. Range validation occurs before allocation.
    const std::size_t variant = parameters.layoutWord0 == 0 ? 0u : 1u;
    std::memcpy(owner->setup, setup.words[variant], kTnsChannelSetupBytes);
    configurePreweights(state + 0x728, sampleRate, parameters.frameLength,
                         load<float>(owner->setup, 0x04));
    if (!skipsShortConfiguration(parameters.rawProfileWord))
        configurePreweights(state + 0x75C, sampleRate, parameters.frameLength / 8,
                             load<float>(owner->setup, 0x08));
    const float sampleRateFloat = fromInt(sampleRate);
    configureBandParameters(owner->longParameters, sampleRateFloat,
                             load<std::int32_t>(state, 0x04), longBands);
    void* lastParameters = owner->longParameters;
    if (!skipsShortConfiguration(parameters.rawProfileWord)) {
        configureBandParameters(owner->shortParameters, sampleRateFloat,
                                 load<std::int32_t>(state, 0x08), *shortBands);
        lastParameters = owner->shortParameters;
    }
    store(lastParameters, 0x44, static_cast<std::uint8_t>(
        load<std::int32_t>(lastParameters, 0x1C) >=
        load<std::int32_t>(lastParameters, 0x20)));
}

}  // namespace

const TnsChannelStaticData& GetNativeTnsChannelStaticData() noexcept
{
    return kStaticData;
}

void* CreateOwnedTnsChannelState(
    OwnedTnsChannelState** out,
    const TnsChannelStateParameters& parameters) noexcept
{
    const std::int32_t sampleRate = detail::TruncateFloatToInt32(parameters.sampleRate);
    if (out == nullptr)
        return makeError(parameters, "null TNS output slot");
    if (parameters.frameLength != 1024 ||
        (parameters.rawProfileWord != 2 && parameters.rawProfileWord != 0x17 &&
         parameters.rawProfileWord != 0x27))
        return makeError(parameters, "unsupported TNS frame length or raw profile word");
    if (parameters.layoutWord0 < 0 || parameters.layoutWord0 > 10)
        return makeError(parameters, "unsupported TNS layout word");
    bool foundRate = false;
    for (const TnsChannelBandLimitRecord& record : kLongFrameBandLimits)
        if (record.sampleRate == sampleRate && parameters.sampleRate == fromInt(sampleRate))
            foundRate = true;
    const SetupRange* const setup = findSetupRange(parameters.bitRate);
    if (!foundRate || setup == nullptr)
        return makeError(parameters, "unsupported TNS sample rate or bitrate range");
    const PamModelBandTableView* const longBands =
        FindNativePamModelBandTable(parameters.frameLength, fromInt(sampleRate), 0);
    const PamModelBandTableView* const shortBands =
        skipsShortConfiguration(parameters.rawProfileWord) ? nullptr :
        FindNativePamModelBandTable(parameters.frameLength, fromInt(sampleRate), 2);
    if (longBands == nullptr ||
        (!skipsShortConfiguration(parameters.rawProfileWord) && shortBands == nullptr))
        return makeError(parameters, "native TNS SFB table is unavailable");

    auto* const owner = new (std::nothrow) OwnedTnsChannelState{};
    if (owner == nullptr)
        return makeError(parameters, "CreateTnsChannel() failed");
    void* const storage = allocate(sizeof(TnsChannelStorage));
    if (storage == nullptr) {
        destroy(owner);
        return makeError(parameters, "CreateTnsChannel() failed");
    }
    auto* const channelStorage = ::new (storage) TnsChannelStorage;
    owner->native = reinterpret_cast<unsigned char*>(channelStorage);
    owner->longParameters = allocate(kTnsChannelParameterBytes);
    owner->shortParameters = allocate(kTnsChannelParameterBytes);
    owner->setup = allocate(kTnsChannelSetupBytes);
    store(owner->native, 0x710, owner->longParameters);
    store(owner->native, 0x718, owner->shortParameters);
    store(owner->native, 0x720, owner->setup);
    if (owner->longParameters == nullptr || owner->shortParameters == nullptr ||
        owner->setup == nullptr) {
        destroy(owner);
        return makeError(parameters, "CreateTnsChannel() failed");
    }
    initializeState(owner, parameters, sampleRate, *setup, *longBands, shortBands);
    *out = owner;
    return nullptr;
}

void* GetOwnedTnsChannelNativeView(OwnedTnsChannelState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

const void* GetOwnedTnsChannelNativeView(const OwnedTnsChannelState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

void DestroyOwnedTnsChannelState(OwnedTnsChannelState* owner) noexcept
{
    destroy(owner);
}

}  // namespace catb::aac::recovered
