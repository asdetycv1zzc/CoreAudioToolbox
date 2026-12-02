#include "psychoacoustic_grouping.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

// The rounded mask index is 0..128, as proved from the captured 725000 span.
// These three original tables each retain exactly the 129 reached raw DWORDs.
constexpr std::uint32_t kLogHighBits[] = {
    0x00000000U, 0x3b5d4000U, 0x3bdc8000U, 0x3c24c000U, 0x3c5ac000U, 0x3c884000U, 0x3ca2c000U, 0x3cbd4000U,
    0x3cd78000U, 0x3cf1c000U, 0x3d05c000U, 0x3d128000U, 0x3d1f4000U, 0x3d2c0000U, 0x3d388000U, 0x3d450000U,
    0x3d518000U, 0x3d5dc000U, 0x3d6a0000U, 0x3d760000U, 0x3d810000U, 0x3d870000U, 0x3d8d0000U, 0x3d92c000U,
    0x3d98c000U, 0x3d9e8000U, 0x3da44000U, 0x3daa0000U, 0x3dafc000U, 0x3db58000U, 0x3dbb4000U, 0x3dc0c000U,
    0x3dc64000U, 0x3dcc0000U, 0x3dd18000U, 0x3dd6c000U, 0x3ddc4000U, 0x3de1c000U, 0x3de70000U, 0x3dec8000U,
    0x3df1c000U, 0x3df70000U, 0x3dfc4000U, 0x3e00c000U, 0x3e034000U, 0x3e05c000U, 0x3e088000U, 0x3e0b0000U,
    0x3e0d8000U, 0x3e100000U, 0x3e128000U, 0x3e150000U, 0x3e178000U, 0x3e1a0000U, 0x3e1c8000U, 0x3e1ec000U,
    0x3e214000U, 0x3e23c000U, 0x3e260000U, 0x3e288000U, 0x3e2ac000U, 0x3e2d4000U, 0x3e2f8000U, 0x3e31c000U,
    0x3e344000U, 0x3e368000U, 0x3e38c000U, 0x3e3b0000U, 0x3e3d4000U, 0x3e3fc000U, 0x3e420000U, 0x3e440000U,
    0x3e464000U, 0x3e488000U, 0x3e4ac000U, 0x3e4d0000U, 0x3e4f4000U, 0x3e514000U, 0x3e538000U, 0x3e55c000U,
    0x3e57c000U, 0x3e5a0000U, 0x3e5c0000U, 0x3e5e4000U, 0x3e604000U, 0x3e624000U, 0x3e648000U, 0x3e668000U,
    0x3e688000U, 0x3e6ac000U, 0x3e6cc000U, 0x3e6ec000U, 0x3e70c000U, 0x3e72c000U, 0x3e74c000U, 0x3e76c000U,
    0x3e78c000U, 0x3e7ac000U, 0x3e7cc000U, 0x3e7ec000U, 0x3e804000U, 0x3e814000U, 0x3e824000U, 0x3e834000U,
    0x3e840000U, 0x3e850000U, 0x3e860000U, 0x3e870000U, 0x3e880000U, 0x3e88c000U, 0x3e89c000U, 0x3e8ac000U,
    0x3e8bc000U, 0x3e8c8000U, 0x3e8d8000U, 0x3e8e8000U, 0x3e8f4000U, 0x3e904000U, 0x3e914000U, 0x3e920000U,
    0x3e930000U, 0x3e93c000U, 0x3e94c000U, 0x3e958000U, 0x3e968000U, 0x3e978000U, 0x3e984000U, 0x3e994000U,
    0x3e9a0000U};

constexpr std::uint32_t kLogLowBits[] = {
    0x00000000U, 0x367a8e44U, 0x368ed49fU, 0x36c21451U, 0x375211d6U, 0x3720ea11U, 0x37e9eb59U, 0x37b87be7U,
    0x37bf2560U, 0x33d597a0U, 0x37806a05U, 0x3820581fU, 0x38223334U, 0x378e3bacU, 0x3810684fU, 0x37feb7aeU,
    0x36a9d609U, 0x37a68163U, 0x376a8b27U, 0x384c8fd6U, 0x3885183eU, 0x3874a760U, 0x380d1154U, 0x38ea42bdU,
    0x384c1571U, 0x38ba66b8U, 0x38e7da3bU, 0x38eee632U, 0x38d00911U, 0x388bbedeU, 0x378a0512U, 0x3894c7a0U,
    0x38e30710U, 0x36db2829U, 0x3729d609U, 0x38fa0e82U, 0x38bc9a75U, 0x383a9297U, 0x38dc83c8U, 0x37eac335U,
    0x38706ac3U, 0x389574c2U, 0x3892d068U, 0x38615032U, 0x3917acf4U, 0x3967a126U, 0x38217840U, 0x38b420abU,
    0x38f9c7b2U, 0x391103bdU, 0x39169a6bU, 0x390dd194U, 0x38eda471U, 0x38a38950U, 0x37f6844aU, 0x395e1cdbU,
    0x390fcffcU, 0x38503e9dU, 0x394b00fdU, 0x38a9910aU, 0x39518a31U, 0x3882d2c2U, 0x392488e4U, 0x397b0affU,
    0x388a22d8U, 0x3902bd5eU, 0x39342f85U, 0x39598811U, 0x3972e6b1U, 0x34d53654U, 0x360ca25eU, 0x39785cc0U,
    0x39630710U, 0x39424ed7U, 0x39165101U, 0x38be5421U, 0x37e7b0c0U, 0x394fd0c3U, 0x38efaaaaU, 0x37a8f566U,
    0x3927c744U, 0x383fa4d5U, 0x392d9e39U, 0x3803feaeU, 0x390a268cU, 0x39692b80U, 0x38789b4fU, 0x3909307dU,
    0x394a601cU, 0x35e67edcU, 0x383e386dU, 0x38a7743dU, 0x38dccec3U, 0x38ff57e0U, 0x39079d8bU, 0x390651a6U,
    0x38f7bad9U, 0x38d0ab82U, 0x38979e7dU, 0x381978eeU, 0x397816c8U, 0x39410cb2U, 0x39015384U, 0x3863fa28U,
    0x39f41065U, 0x39c7668aU, 0x39968afaU, 0x39430db9U, 0x38a18cf3U, 0x39eb2907U, 0x39a9e10cU, 0x39492800U,
    0x385a53d1U, 0x39ce0cf7U, 0x3979c7b2U, 0x389f5d99U, 0x39ceefcbU, 0x39646a39U, 0x380d7a9bU, 0x39ad6650U,
    0x390ac3b8U, 0x39d9a9a8U, 0x39548a99U, 0x39f73c4bU, 0x3980960eU, 0x374b3d5aU, 0x39888f1eU, 0x37679a07U,
    0x39826a13U};

constexpr std::uint32_t kReciprocalBits[] = {
    0x40000000U, 0x3ffe03f8U, 0x3ffc0fc1U, 0x3ffa232dU, 0x3ff83e10U, 0x3ff6603eU, 0x3ff4898dU, 0x3ff2b9d6U,
    0x3ff0f0f1U, 0x3fef2eb7U, 0x3fed7304U, 0x3febbdb3U, 0x3fea0ea1U, 0x3fe865acU, 0x3fe6c2b4U, 0x3fe52598U,
    0x3fe38e39U, 0x3fe1fc78U, 0x3fe07038U, 0x3fdee95cU, 0x3fdd67c9U, 0x3fdbeb62U, 0x3fda740eU, 0x3fd901b2U,
    0x3fd79436U, 0x3fd62b81U, 0x3fd4c77bU, 0x3fd3680dU, 0x3fd20d21U, 0x3fd0b6a0U, 0x3fcf6475U, 0x3fce168aU,
    0x3fcccccdU, 0x3fcb8728U, 0x3fca4588U, 0x3fc907daU, 0x3fc7ce0cU, 0x3fc6980cU, 0x3fc565c8U, 0x3fc43730U,
    0x3fc30c31U, 0x3fc1e4bcU, 0x3fc0c0c1U, 0x3fbfa030U, 0x3fbe82faU, 0x3fbd6910U, 0x3fbc5264U, 0x3fbb3ee7U,
    0x3fba2e8cU, 0x3fb92144U, 0x3fb81703U, 0x3fb70fbbU, 0x3fb60b61U, 0x3fb509e7U, 0x3fb40b41U, 0x3fb30f63U,
    0x3fb21643U, 0x3fb11fd4U, 0x3fb02c0bU, 0x3faf3adeU, 0x3fae4c41U, 0x3fad602bU, 0x3fac7692U, 0x3fab8f6aU,
    0x3faaaaabU, 0x3fa9c84aU, 0x3fa8e83fU, 0x3fa80a81U, 0x3fa72f05U, 0x3fa655c4U, 0x3fa57eb5U, 0x3fa4a9cfU,
    0x3fa3d70aU, 0x3fa3065eU, 0x3fa237c3U, 0x3fa16b31U, 0x3fa0a0a1U, 0x3f9fd80aU, 0x3f9f1166U, 0x3f9e4cadU,
    0x3f9d89d9U, 0x3f9cc8e1U, 0x3f9c09c1U, 0x3f9b4c70U, 0x3f9a90e8U, 0x3f99d723U, 0x3f991f1aU, 0x3f9868c8U,
    0x3f97b426U, 0x3f97012eU, 0x3f964fdaU, 0x3f95a025U, 0x3f94f209U, 0x3f944581U, 0x3f939a86U, 0x3f92f114U,
    0x3f924925U, 0x3f91a2b4U, 0x3f90fdbcU, 0x3f905a38U, 0x3f8fb824U, 0x3f8f177aU, 0x3f8e7835U, 0x3f8dda52U,
    0x3f8d3dcbU, 0x3f8ca29cU, 0x3f8c08c1U, 0x3f8b7034U, 0x3f8ad8f3U, 0x3f8a42f8U, 0x3f89ae41U, 0x3f891ac7U,
    0x3f888889U, 0x3f87f781U, 0x3f8767abU, 0x3f86d905U, 0x3f864b8aU, 0x3f85bf37U, 0x3f853408U, 0x3f84a9faU,
    0x3f842108U, 0x3f839930U, 0x3f83126fU, 0x3f828cc0U, 0x3f820821U, 0x3f81848eU, 0x3f810204U, 0x3f808081U,
    0x3f800000U};

static_assert(sizeof(kLogHighBits) / sizeof(kLogHighBits[0]) == 129);
static_assert(sizeof(kLogLowBits) / sizeof(kLogLowBits[0]) == 129);
static_assert(sizeof(kReciprocalBits) / sizeof(kReciprocalBits[0]) == 129);

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t toBits(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

template <class T>
T read(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset, sizeof(value));
    return value;
}

#if 0  // Retained original scalar SSE wrappers.
float add(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
float subtract(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
float multiply(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
float divide(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
float minimum(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_min_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
float maximum(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(first), _mm_set_ss(second)));
}
#endif

float add(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}
float subtract(float first, float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}
float multiply(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}
float divide(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}
float minimum(float first, float second) noexcept
{
    return detail::MinFloat32SecondOnTie(first, second);
}
float maximum(float first, float second) noexcept
{
    return detail::MaxFloat32SecondOnTie(first, second);
}

bool belowOrEqualOrUnordered(float first, float second) noexcept
{
    // COMISS followed by JBE, as in the four grouping split comparisons.
    return !(first > second);
}

void writeDecision(void* channel, std::size_t offset, std::uint32_t value) noexcept
{
    unsigned char* const decision = read<unsigned char*>(channel, 0x248);
    std::memcpy(decision + offset, &value, sizeof(value));
}

}  // namespace

float EvaluatePamPositiveFloatLogSelectorZero(float input) noexcept
{
    const std::uint32_t inputBits = toBits(input);
    std::uint32_t mantissa = inputBits & 0x007fffffU;
    std::uint32_t lookupSource = inputBits;
    std::int32_t exponent = static_cast<std::int32_t>(inputBits >> 23) - 0x7f;
    const float one = fromBits(0x3f800000U);
    // The native near-one test retains the original input difference, including
    // when the subsequent positive subnormal normalization rewrites mantissa.
    const float difference = subtract(input, one);
    if (exponent == -127) {
        const float normalized = subtract(fromBits(mantissa | 0x3f800000U), one);
        const std::uint32_t normalizedBits = toBits(normalized);
        mantissa = normalizedBits & 0x007fffffU;
        lookupSource = mantissa;
        exponent = static_cast<std::int32_t>(normalizedBits >> 23) - 0xfd;
    }
    const float exponentValue = static_cast<float>(exponent);
    const std::uint32_t rounded = (lookupSource & 0x007f0000U) +
                                  ((lookupSource & 0x00008000U) << 1);
    const float absoluteDifference = fromBits(toBits(difference) & 0x7fffffffU);
    if (absoluteDifference < fromBits(0x3d800000U)) {
        const float d = subtract(input, one);
        const float denominator = add(fromBits(0x40000000U), d);
        const float quotient = divide(d, denominator);
        const float product = multiply(d, quotient);
        const float twice = add(quotient, quotient);
        const float squared = multiply(twice, twice);
        const float cubed = multiply(twice, squared);
        const float coefficient = add(multiply(squared, fromBits(0x3c4ccccdU)),
                                       fromBits(0x3daaaaabU));
        float correction = subtract(multiply(coefficient, cubed), product);
        const float high = fromBits(toBits(d) & 0xffff0000U);
        correction = add(correction, subtract(d, high));
        const float first = multiply(high, fromBits(0x3a37b152U));
        const float second = multiply(correction, fromBits(0x3a37b152U));
        const float third = multiply(correction, fromBits(0x3ede0000U));
        const float fourth = multiply(high, fromBits(0x3ede0000U));
        return add(add(add(first, second), third), fourth);
    }

    const std::uint32_t index = rounded >> 16;
    const float tableDifference = subtract(fromBits(rounded | 0x3f000000U),
                                           fromBits(mantissa | 0x3f000000U));
    const float delta = multiply(tableDifference, fromBits(kReciprocalBits[index]));
    const float linear = add(multiply(delta, fromBits(0x3eaaaaabU)),
                              fromBits(0x3f000000U));
    const float squared = multiply(delta, delta);
    const float correction = multiply(add(delta, multiply(linear, squared)),
                                       fromBits(0x3ede5bd9U));
    const float exponentLow = multiply(fromBits(0x39826a13U), exponentValue);
    const float low = add(subtract(exponentLow, correction), fromBits(kLogLowBits[index]));
    const float exponentHigh = multiply(fromBits(0x3e9a0000U), exponentValue);
    const float high = add(exponentHigh, fromBits(kLogHighBits[index]));
    return add(high, low);
}

void UpdatePsychoacousticShortWindowGroups(
    void* nativeChannel, const void* modelBlock, std::int32_t bandCount) noexcept
{
    if (bandCount < 6) {
        writeDecision(nativeChannel, 0x64, 3);
        writeDecision(nativeChannel, 0x44, 2);
        writeDecision(nativeChannel, 0x48, 2);
        writeDecision(nativeChannel, 0x4c, 3);
        return;
    }
    const std::int32_t half = bandCount >> 1;
    const float scaleFirst = divide(fromBits(0x41200000U), static_cast<float>(half - 2));
    const float scaleSecond = divide(fromBits(0x41200000U),
                                      static_cast<float>(bandCount - half));
    const float rowBias = fromBits(0x42c80000U);
    float firstMeans[8];
    float secondMeans[8];
    for (std::size_t row = 0; row < 8; ++row) {
        const std::size_t rowOffset = 0x7ec + row * 0x3c;
        std::int32_t band = 2;
        float firstSum = 0.0f;
        float secondSum = 0.0f;
        for (; band < half; ++band) {
            const float value = read<float>(modelBlock, rowOffset +
                                            static_cast<std::size_t>(band) * sizeof(float));
            const float transformed = EvaluatePamPositiveFloatLogSelectorZero(add(value, rowBias));
            firstSum = add(firstSum, transformed);
        }
        firstMeans[row] = multiply(firstSum, scaleFirst);
        for (; band < bandCount; ++band) {
            const float value = read<float>(modelBlock, rowOffset +
                                            static_cast<std::size_t>(band) * sizeof(float));
            const float transformed = EvaluatePamPositiveFloatLogSelectorZero(add(value, rowBias));
            secondSum = add(secondSum, transformed);
        }
        secondMeans[row] = multiply(secondSum, scaleSecond);
    }

    std::uint8_t boundaries[8];
    for (std::size_t index = 1; index < 8; ++index)
        boundaries[index] = 0;
    std::int32_t row = 0;
    std::int32_t groupLength = 1;
    float minimumFirst = firstMeans[0];
    float minimumSecond = secondMeans[0];
    float maximumFirst = firstMeans[0];
    float maximumSecond = secondMeans[0];
    float sumFirst = firstMeans[0];
    float sumSecond = secondMeans[0];
    const float upperAllowance = fromBits(0x40e00000U);
    const float lowerAllowance = fromBits(0x40400000U);
    while (row < 8) {
        const float length = static_cast<float>(groupLength);
        if (belowOrEqualOrUnordered(multiply(add(minimumFirst, upperAllowance), length), sumFirst) ||
            belowOrEqualOrUnordered(sumFirst, multiply(subtract(maximumFirst, lowerAllowance), length)) ||
            belowOrEqualOrUnordered(multiply(add(minimumSecond, upperAllowance), length), sumSecond) ||
            belowOrEqualOrUnordered(sumSecond, multiply(subtract(maximumSecond, lowerAllowance), length))) {
            // Mark the current row as the new group, then re-evaluate that row
            // alone. The source does not advance the row on this reset branch.
            minimumFirst = firstMeans[row];
            minimumSecond = secondMeans[row];
            groupLength = 1;
            boundaries[row] = 1;
            maximumFirst = minimumFirst;
            maximumSecond = minimumSecond;
            sumFirst = minimumFirst;
            sumSecond = minimumSecond;
        } else {
            if (row > 6)
                break;
            const float nextFirst = firstMeans[row + 1];
            ++row;
            minimumFirst = minimum(minimumFirst, nextFirst);
            maximumFirst = maximum(maximumFirst, nextFirst);
            ++groupLength;
            const float nextSecond = secondMeans[row];
            minimumSecond = minimum(minimumSecond, nextSecond);
            maximumSecond = maximum(maximumSecond, nextSecond);
            sumFirst = add(sumFirst, nextFirst);
            sumSecond = add(sumSecond, nextSecond);
        }
    }

    std::uint32_t count = 0;
    std::uint32_t repeat = 1;
    for (std::size_t index = 1; index < 8; ++index) {
        if (boundaries[index] == 1) {
            writeDecision(nativeChannel, 0x44 + count * sizeof(std::uint32_t), repeat);
            ++count;
            repeat = 0;
        }
        ++repeat;
    }
    writeDecision(nativeChannel, 0x44 + count * sizeof(std::uint32_t), repeat);
    writeDecision(nativeChannel, 0x64, count + 1);
}

}  // namespace catb::aac::recovered
