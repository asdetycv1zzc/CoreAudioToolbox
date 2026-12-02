#include "tns_filter.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <immintrin.h>  // Retained CPU-specific dependency.
#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kForwardFilterTag = 0x46493031;
constexpr std::size_t kAlignment = 16;
constexpr std::int32_t kMaximumCoefficientCount = 13;
constexpr std::int32_t kMaximumSampleCount = 1024;
constexpr std::size_t kReversedCoefficientsOffset = 0x08;
constexpr std::size_t kDelayOffset = 0x10;
constexpr std::size_t kCoefficientCountOffset = 0x18;
constexpr std::size_t kShortCountLimitOffset = 0x20;
constexpr std::size_t kTransformStateOffset = 0x30;
constexpr std::size_t kTransformDataOffset = 0x38;
constexpr std::size_t kTransformLengthOffset = 0x40;
constexpr std::size_t kDelayPositionOffset = 0x44;
constexpr std::size_t kOutputOffset = 0x80;
constexpr std::size_t kOwnedOffset = 0x90;

static_assert(sizeof(void*) == 8);

struct ForwardFilterState {
    unsigned char* native = nullptr;
};

template <typename T>
T Read(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void Write(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

std::int32_t CreateForwardFilterState(
    ForwardFilterState* state, const float* polynomial,
    std::int32_t coefficientCount, std::int32_t cpuSelector) noexcept
{
    // The selected constructor's TNS count range takes the no-transform arm.
    if (state == nullptr || polynomial == nullptr)
        return -8;
    if (coefficientCount < 1 || coefficientCount > kMaximumCoefficientCount)
        return -26;

    const std::size_t count = static_cast<std::size_t>(coefficientCount);
    const std::size_t coefficientBytes = (count * 4 + 15) & ~std::size_t{15};
    const std::size_t delayBytes = (count * 12 + 31) & ~std::size_t{15};
    const std::size_t storageBytes = coefficientBytes + delayBytes + 0x40B0;
    auto* const native = static_cast<unsigned char*>(::operator new(
        storageBytes, std::align_val_t{kAlignment}, std::nothrow));
    if (native == nullptr)
        return -9;

    // Start one float array without changing the native allocation or offsets.
    auto* const coefficients = ::new (static_cast<void*>(native + 0xA0))
        float[(storageBytes - 0xA0) / sizeof(float)];
    auto* const delay = coefficients + coefficientBytes / sizeof(float);
    auto* const auxiliary = native + 0xA0 + coefficientBytes + delayBytes;
    auto* const output = coefficients +
        (0x10 + coefficientBytes + delayBytes) / sizeof(float);
    Write<std::uint32_t>(native, 0, kForwardFilterTag);
    Write<float*>(native, kReversedCoefficientsOffset, coefficients);
    Write<float*>(native, kDelayOffset, delay);
    Write<std::int32_t>(native, kCoefficientCountOffset, coefficientCount);
    const std::int32_t shortAlignment =
        (cpuSelector == 5 || cpuSelector == 6) ? 8 : 4;
    Write<std::int32_t>(native, kShortCountLimitOffset,
        ((coefficientCount + shortAlignment - 1) & ~(shortAlignment - 1)) + 1);
    Write<void*>(native, kTransformStateOffset, nullptr);
    Write<void*>(native, kTransformDataOffset, nullptr);
    Write<std::int32_t>(native, kTransformLengthOffset, -1);
    Write<std::int32_t>(native, kDelayPositionOffset, 0);
    Write<std::uint64_t>(native, 0x48, 0);
    Write<std::uint64_t>(native, 0x50, 0);
    Write<std::int32_t>(native, 0x60, coefficientCount);
    Write<float*>(native, 0x68, output);
    Write<std::int32_t>(native, 0x78, 0);
    Write<float*>(native, kOutputOffset, output);
    Write<unsigned char*>(native, 0x88, auxiliary);
    Write<std::int32_t>(native, kOwnedOffset, 1);
    for (std::int32_t index = 0; index < coefficientCount; ++index)
        std::memcpy(coefficients + index, polynomial + coefficientCount - index - 1,
                    sizeof(float));
    std::memset(delay, 0, count * sizeof(float));
    state->native = native;
    return 0;
}

float AddProduct(float sum, float sample, float coefficient) noexcept
{
    /* Retained SSE multiply/add:
    return _mm_cvtss_f32(_mm_add_ss(
        _mm_set_ss(sum), _mm_mul_ss(_mm_set_ss(sample), _mm_set_ss(coefficient))));
    */
    return detail::AddFloat32(sum, detail::MultiplyFloat32(sample, coefficient));
}

float FilterSample(const float* source, const float* coefficients,
                   std::int32_t coefficientCount,
                   std::int32_t cpuSelector) noexcept
{
    std::int32_t index = 0;
    float result = 0.0f;
    if (cpuSelector == 0 && coefficientCount >= 8) {
        // Retained SSE lane order, expressed as ordinary scalar operations.
        float lanes[4] = {};
        for (int lane = 0; lane < 4; ++lane) {
            lanes[lane] = detail::AddFloat32(lanes[lane],
                detail::MultiplyFloat32(source[lane], coefficients[lane]));
            lanes[lane] = detail::AddFloat32(lanes[lane],
                detail::MultiplyFloat32(source[lane + 4], coefficients[lane + 4]));
        }
        const float even = detail::AddFloat32(lanes[0], lanes[2]);
        const float odd = detail::AddFloat32(lanes[1], lanes[3]);
        result = detail::AddFloat32(even, odd);
        index = 8;
    }
    for (; index < coefficientCount; ++index)
        result = AddProduct(result, source[index], coefficients[index]);
    return result;
}

std::int32_t ProcessForwardFilterState(
    float* samples, std::int32_t count, ForwardFilterState* state,
    std::int32_t cpuSelector) noexcept
{
    // 1F780 forwards the same buffer as both 08BA40 sample arguments.
    if (samples == nullptr || state == nullptr || state->native == nullptr)
        return -8;
    if (count < 1 || count > kMaximumSampleCount)
        return -6;
    unsigned char* const native = state->native;
    if (Read<std::uint32_t>(native, 0) != kForwardFilterTag)
        return -17;

    const std::int32_t coefficientCount =
        Read<std::int32_t>(native, kCoefficientCountOffset);
    const float* const coefficients =
        Read<const float*>(native, kReversedCoefficientsOffset);
    float* const delay = Read<float*>(native, kDelayOffset) +
        Read<std::int32_t>(native, kDelayPositionOffset);
    float* const output = Read<float*>(native, kOutputOffset);
    const std::int32_t shortCountLimit =
        Read<std::int32_t>(native, kShortCountLimitOffset);
    Write<std::int32_t>(native, kDelayPositionOffset, 0);

    // The selected F1 constructor's TNS coefficient range takes its
    // no-transform arm; the direct path stages results before copying back.
    if (count > shortCountLimit) {
        const std::int32_t startupAlignment =
            (cpuSelector == 5 || cpuSelector == 6) ? 8 : 4;
        const std::int32_t startupCount =
            (coefficientCount + startupAlignment - 1) & ~(startupAlignment - 1);
        std::memcpy(delay + coefficientCount, samples,
                    static_cast<std::size_t>(shortCountLimit) * sizeof(float));
        for (std::int32_t index = 0; index < startupCount; ++index)
            output[index] = FilterSample(delay + index + 1, coefficients,
                                         coefficientCount, cpuSelector);

        std::memcpy(Read<float*>(native, kDelayOffset),
                    samples + count - coefficientCount,
                    static_cast<std::size_t>(coefficientCount) * sizeof(float));
        for (std::int32_t index = startupCount; index < count; ++index)
            output[index] = FilterSample(samples + index + 1 - coefficientCount,
                                         coefficients, coefficientCount,
                                         cpuSelector);
    }
    else {
        std::memcpy(delay + coefficientCount, samples,
                    static_cast<std::size_t>(count) * sizeof(float));
        for (std::int32_t index = 0; index < count; ++index)
            output[index] = FilterSample(delay + index + 1, coefficients,
                                         coefficientCount, cpuSelector);
        // 18D5A0 copies exactly coefficientCount DWORDs with memmove. Its
        // positive count and two nonnull pointers are guaranteed by this state.
        std::memmove(Read<float*>(native, kDelayOffset), delay + count,
                     static_cast<std::size_t>(coefficientCount) * sizeof(float));
    }
    std::memcpy(samples, output, static_cast<std::size_t>(count) * sizeof(float));
    return 0;
}

std::int32_t DestroyForwardFilterState(ForwardFilterState* state) noexcept
{
    if (state == nullptr || state->native == nullptr)
        return -8;
    unsigned char* const native = state->native;
    const std::uint32_t tag = Read<std::uint32_t>(native, 0);
    if (tag != 0x46493031 && tag != 0x46493033 &&
        tag != 0x46493333 && tag != 0x46493334)
        return -17;
    if (Read<std::int32_t>(native, kOwnedOffset) != 0) {
        // This constructor's n<64 arm does not allocate a transform child.
        ::operator delete(native, std::align_val_t{kAlignment});
        state->native = nullptr;
    }
    return 0;
}

}  // namespace

void ApplyTnsForwardFilterForSelector(
    float* samples, std::int32_t count, const float* polynomial,
    std::int32_t coefficientCount, std::int32_t cpuSelector) noexcept
{
    ForwardFilterState state;
    (void)CreateForwardFilterState(&state, polynomial, coefficientCount, cpuSelector);
    (void)ProcessForwardFilterState(samples, count, &state, cpuSelector);
    (void)DestroyForwardFilterState(&state);
}

void ApplyTnsForwardFilterSelectorZero(
    float* samples, std::int32_t count, const float* polynomial,
    std::int32_t coefficientCount) noexcept
{
    ApplyTnsForwardFilterForSelector(samples, count, polynomial, coefficientCount, 0);
}

}  // namespace catb::aac::recovered
