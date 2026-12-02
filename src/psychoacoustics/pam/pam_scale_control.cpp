#include "pam_scale_control.h"

#include "pam_arithmetic.h"
#include "pam_indexed_scaling.h"
#include "pam_quantization.h"
#include "detail/portable_numeric.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

// Original 18063F200, all 128 DWORDs, in increasing address order.
constexpr std::uint32_t kSeedLogTable[] = {
    0x3c8ab419, 0x3d4f3fd6, 0x3dac0b09, 0x3deff072, 0x3e19a917, 0x3e3b191b, 0x3e5c493e, 0x3e7d3a71,
    0x3e8ef6d1, 0x3e9f31dc, 0x3eaf4ecc, 0x3ebf4e0e, 0x3ecf300f, 0x3edef53b, 0x3eee9df8, 0x3efe2aac,
    0x3f06cdde, 0x3f0e78c4, 0x3f161638, 0x3f1da66a, 0x3f252986, 0x3f2c9fba, 0x3f340932, 0x3f3b6619,
    0x3f42b699, 0x3f49fadd, 0x3f51330c, 0x3f585f4e, 0x3f5f7fcb, 0x3f6694a9, 0x3f6d9e0e, 0x3f749c1e,
    0x3f7b8eff, 0x3f813b69, 0x3f84a9de, 0x3f8812f0, 0x3f8b76ae, 0x3f8ed52a, 0x3f922e74, 0x3f95829c,
    0x3f98d1b2, 0x3f9c1bc4, 0x3f9f60e2, 0x3fa2a11b, 0x3fa5dc7d, 0x3fa91317, 0x3fac44f7, 0x3faf722a,
    0x3fb29abe, 0x3fb5bec1, 0x3fb8de40, 0x3fbbf947, 0x3fbf0fe3, 0x3fc22222, 0x3fc5300e, 0x3fc839b4,
    0x3fcb3f21, 0x3fce405f, 0x3fd13d7a, 0x3fd4367e, 0x3fd72b76, 0x3fda1c6d, 0x3fdd096d, 0x3fdff281,
    0x3fe2d7b3, 0x3fe5b90f, 0x3fe8969d, 0x3feb7068, 0x3fee467b, 0x3ff118dd, 0x3ff3e79a, 0x3ff6b2ba,
    0x3ff97a47, 0x3ffc3e49, 0x3ffefeca, 0x4000dde9, 0x40023ab6, 0x400395cf, 0x4004ef38, 0x400646f7,
    0x40079d0e, 0x4008f182, 0x400a4458, 0x400b9592, 0x400ce535, 0x400e3344, 0x400f7fc4, 0x4010cab8,
    0x40121424, 0x40135c0b, 0x4014a271, 0x4015e75a, 0x40172ac8, 0x40186cc0, 0x4019ad45, 0x401aec59,
    0x401c2a01, 0x401d6640, 0x401ea118, 0x401fda8d, 0x402112a2, 0x4022495b, 0x40237eb9, 0x4024b2c1,
    0x4025e575, 0x402716d7, 0x402846ec, 0x402975b6, 0x402aa337, 0x402bcf72, 0x402cfa6a, 0x402e2422,
    0x402f4c9d, 0x403073dd, 0x403199e4, 0x4032beb6, 0x4033e254, 0x403504c1, 0x40362601, 0x40374614,
    0x403864ff, 0x403982c2, 0x403a9f61, 0x403bbadd, 0x403cd539, 0x403dee78, 0x403f069b, 0x40401da5,
};
static_assert(sizeof(kSeedLogTable) / sizeof(kSeedLogTable[0]) == 128);
static_assert(sizeof(float) == 4 && sizeof(std::int32_t) == 4);

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t signedBits(std::uint32_t bits) noexcept
{
    return bits <= 0x7fffffffu ? static_cast<std::int32_t>(bits)
                             : -1 - static_cast<std::int32_t>(~bits);
}

float seedLog(std::uint32_t bits) noexcept
{
    const std::int32_t word = signedBits(bits);
    const std::int32_t shifted = word >= 0 ? word / 0x800000
                                         : -1 - ((-1 - word) / 0x800000);
    const float product = detail::MultiplyFloat32(
        static_cast<float>(shifted - 127), floatFromBits(0x4040a8c1u));
    const float entry = floatFromBits(kSeedLogTable[(bits >> 16) & 0x7fu]);
    return detail::AddFloat32(product, entry);
}

// Original 18063F400: 40A830's seven-mantissa-bit exponent table.
constexpr std::uint32_t kExponentTable[] = {
    0x3bb84e23, 0x3c89b189, 0x3ce49b1e, 0x3d1f6985, 0x3d4c2dfe, 0x3d789c4c, 0x3d925adc, 0x3da83dc2,
    0x3dbdf775, 0x3dd3888f, 0x3de8f1a7, 0x3dfe3350, 0x3e09a70e, 0x3e14214a, 0x3e1e88a3, 0x3e28dd5d,
    0x3e331fb8, 0x3e3d4ff6, 0x3e476e57, 0x3e517b19, 0x3e5b7679, 0x3e6560b2, 0x3e6f39ff, 0x3e79029a,
    0x3e815d5d, 0x3e86314c, 0x3e8afd34, 0x3e8fc130, 0x3e947d5a, 0x3e9931cb, 0x3e9dde9d, 0x3ea283e8,
    0x3ea721c4, 0x3eabb849, 0x3eb0478e, 0x3eb4cfa9, 0x3eb950b2, 0x3ebdcabd, 0x3ec23de2, 0x3ec6aa34,
    0x3ecb0fc8, 0x3ecf6eb4, 0x3ed3c70a, 0x3ed818df, 0x3edc6447, 0x3ee0a953, 0x3ee4e818, 0x3ee920a6,
    0x3eed5311, 0x3ef17f6a, 0x3ef5a5c2, 0x3ef9c62b, 0x3efde0b6, 0x3f00fab9, 0x3f030239, 0x3f0506e2,
    0x3f0708bc, 0x3f0907cf, 0x3f0b0422, 0x3f0cfdbe, 0x3f0ef4a9, 0x3f10e8eb, 0x3f12da8b, 0x3f14c990,
    0x3f16b601, 0x3f189fe4, 0x3f1a8742, 0x3f1c6c1f, 0x3f1e4e83, 0x3f202e74, 0x3f220bf9, 0x3f23e718,
    0x3f25bfd6, 0x3f27963a, 0x3f296a4a, 0x3f2b3c0c, 0x3f2d0b85, 0x3f2ed8bc, 0x3f30a3b5, 0x3f326c77,
    0x3f343306, 0x3f35f769, 0x3f37b9a4, 0x3f3979bd, 0x3f3b37b9, 0x3f3cf39d, 0x3f3ead6e, 0x3f406531,
    0x3f421aeb, 0x3f43cea0, 0x3f458055, 0x3f473010, 0x3f48ddd4, 0x3f4a89a7, 0x3f4c338c, 0x3f4ddb88,
    0x3f4f819f, 0x3f5125d7, 0x3f52c832, 0x3f5468b6, 0x3f560765, 0x3f57a446, 0x3f593f5a, 0x3f5ad8a8,
    0x3f5c7031, 0x3f5e05fb, 0x3f5f9a09, 0x3f612c5e, 0x3f62bcff, 0x3f644bf0, 0x3f65d933, 0x3f6764cd,
    0x3f68eec1, 0x3f6a7712, 0x3f6bfdc5, 0x3f6d82db, 0x3f6f065a, 0x3f708843, 0x3f72089b, 0x3f738765,
    0x3f7504a4, 0x3f76805a, 0x3f77fa8c, 0x3f79733c, 0x3f7aea6d, 0x3f7c6023, 0x3f7dd460, 0x3f7f4728,
};
static_assert(sizeof(kExponentTable) / sizeof(kExponentTable[0]) == 128);

template <typename T>
T load(const void* base, std::int64_t offset) noexcept
{
    T value;
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(offset);
    std::memcpy(&value, reinterpret_cast<const void*>(address), sizeof(value));
    return value;
}

template <typename T>
void store(void* base, std::int64_t offset, T value) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(offset);
    std::memcpy(reinterpret_cast<void*>(address), &value, sizeof(value));
}

std::int32_t add32(std::int32_t left, std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) + static_cast<std::uint32_t>(right));
}

std::int32_t sub32(std::int32_t left, std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) - static_cast<std::uint32_t>(right));
}

float addFloat(float left, float right) noexcept
{
    return detail::AddFloat32(left, right);
}

float subFloat(float left, float right) noexcept
{
    return detail::SubtractFloat32(left, right);
}

float mulFloat(float left, float right) noexcept
{
    return detail::MultiplyFloat32(left, right);
}

float integerFloat(std::int32_t value) noexcept
{
    return static_cast<float>(value);
}

std::int32_t ceilInteger(float value) noexcept
{
    return detail::TruncateDoubleToInt32(std::ceil(static_cast<double>(value)));
}

std::int32_t word(const void* g, std::int64_t offset) noexcept
{
    return load<std::int32_t>(g, offset);
}

bool ordinary(const void* g, std::int32_t index) noexcept
{
    const void* flags = load<const void*>(g, 0x6068);
    return (load<unsigned char>(flags, static_cast<std::int64_t>(index) * 4) & 0x20u) == 0;
}

std::int64_t scaleOffset(std::int32_t index) noexcept
{
    return 0x6090 + static_cast<std::int64_t>(index) * 4;
}

const unsigned char* recordAt(const void* g, std::int32_t index) noexcept
{
    return static_cast<const unsigned char*>(g) + 0x4420 +
           static_cast<std::int64_t>(index) * 0x28;
}

float recordPeak(const void* record) noexcept
{
    return load<float>(load<const void*>(record, 0x18),
                       static_cast<std::int64_t>(word(record, 8)) * 4);
}

std::uint32_t recordPeakBits(const void* record) noexcept
{
    return load<std::uint32_t>(load<const void*>(record, 0x18),
                               static_cast<std::int64_t>(word(record, 8)) * 4);
}

float exponentTableValue(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    const std::int32_t raw = signedBits(bits);
    const std::int32_t exponent = raw >= 0 ? raw / 0x800000
                                         : -1 - ((-1 - raw) / 0x800000);
    return subFloat(addFloat(integerFloat(exponent),
                             floatFromBits(kExponentTable[(bits >> 16) & 0x7fu])),
                    floatFromBits(0x42fe0000u));
}

}  // namespace

void ComputePamScaleSeedLogarithms(const float* source, float* destination,
                                   std::int32_t count) noexcept
{
    for (std::int32_t index = 0; index < count; ++index) {
        std::uint32_t bits;
        std::memcpy(&bits, source + index, sizeof(bits));
        const float result = seedLog(bits);
        std::memcpy(destination + index, &result, sizeof(result));
    }
}

void PreparePamScaleAnchors(std::int32_t channelCount, void* const* channels,
                            std::uint32_t mode, ScalarLogErrorHandler logError)
{
    if (channelCount <= 0)
        return;
    alignas(16) float values[52];
    alignas(16) float weights[52];
    alignas(16) std::int32_t converted[52];

    // Complete the same phase for every channel before advancing the phase.
    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        void* g = channels[channel];
        std::int32_t physical = 0;
        for (std::int32_t row = 0; row < word(g, 0x56f0); ++row) {
            const std::int32_t width = word(g, 0x6064);
            std::int32_t count = 0;
            for (std::int32_t column = 0; column < width; ++column) {
                if (ordinary(g, physical)) {
                    const void* record = recordAt(g, physical);
                    values[count] = load<float>(record, 0x24);
                    weights[count] = mulFloat(integerFloat(word(record, 4)),
                                              load<float>(record, 0x20));
                    ++count;
                }
                physical = add32(physical, 1);
            }
            (void)AddPamFloatConstantSelectorZero(values, floatFromBits(0x3f800000u), values, count);
            ComputePamScaleSeedLogarithms(values, values, count);
            ComputePamScaleSeedLogarithms(weights, weights, count);
            (void)ScalePamFloatBufferSelectorZero(values, floatFromBits(0x3e800000u), values, count);
            (void)AddPamFloatBuffersSelectorZero(values, weights, values, count);
            (void)ScalePamFloatBufferSelectorZero(values, floatFromBits(0x3f628f5du), values, count);
            (void)AddPamFloatConstantSelectorZero(values, floatFromBits(0xc0eee148u), values, count);
            (void)ConvertPamFloatsToIntegersSelectorZero(values, converted, count);
            const std::int32_t rowStart = sub32(physical, width);
            std::int32_t next = 0;
            for (std::int32_t column = 0; column < width; ++column) {
                const std::int32_t index = add32(rowStart, column);
                if (ordinary(g, index))
                    store(g, scaleOffset(index), converted[next++]);
            }
            g = channels[channel];
            physical = add32(physical, sub32(word(g, 0x6060), width));
        }
    }

    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        void* g = channels[channel];
        std::int32_t firstValue = 0;
        std::int32_t skipped = 0;
        bool found = false;
        std::int32_t flagBase = 0;
        for (std::int32_t row = 0; row < word(g, 0x56f0) && !found; ++row) {
            for (std::int32_t column = 0; column < word(g, 0x6064); ++column) {
                if (ordinary(g, add32(flagBase, column))) {
                    // Native lookup uses the skipped-entry cursor, not flagBase.
                    firstValue = word(g, scaleOffset(skipped));
                    found = true;
                    break;
                }
                skipped = add32(skipped, 1);
            }
            flagBase = add32(flagBase, word(g, 0x6060));
        }
        store(g, 0x6450, sub32(4, firstValue));
        std::int32_t previous = 0;
        std::int32_t physical = 0;
        for (std::int32_t row = 0; row < word(channels[channel], 0x56f0); ++row) {
            std::int32_t column = 0;
            for (; column < word(channels[channel], 0x6064); ++column) {
                if (ordinary(channels[channel], physical)) {
                    std::int32_t value = sub32(word(g, scaleOffset(physical)), firstValue);
                    const std::int32_t delta = sub32(value, previous);
                    if (delta >= 61)
                        value = add32(previous, 60);
                    else if (delta < -60)
                        value = sub32(previous, 60);
                    store(g, scaleOffset(physical), value);
                    previous = value;
                }
                store(g, 0x6270 + static_cast<std::int64_t>(physical) * 4, std::int32_t{1});
                physical = add32(physical, 1);
            }
            for (; column < word(channels[channel], 0x6060); ++column) {
                store(g, scaleOffset(physical), std::int32_t{0});
                physical = add32(physical, 1);
            }
        }
    }

    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        void* g = channels[channel];
        std::int32_t physical = 0;
        std::int32_t maximum = -100;
        for (std::int32_t row = 0; row < word(g, 0x56f0); ++row) {
            const std::int32_t width = word(g, 0x6064);
            const std::int32_t rowStart = physical;
            if (mode == 0x20u) {
                std::int32_t count = 0;
                for (std::int32_t column = 0; column < width; ++column) {
                    if (ordinary(g, physical)) {
                        const std::uint32_t bits = recordPeakBits(recordAt(g, physical));
                        std::memcpy(values + count, &bits, sizeof(bits));
                        ++count;
                    }
                    physical = add32(physical, 1);
                }
                std::memmove(weights, values, static_cast<std::size_t>(count) * 4);
                ComputePamScaleSeedLogarithms(values, values, count);
                (void)ScalePamFloatBufferSelectorZero(values, floatFromBits(0x3fe2c6e6u), values, count);
                (void)AddPamFloatConstantSelectorZero(values, floatFromBits(0xc411535au), values, count);
                (void)ConvertPamFloatsToIntegersSelectorZero(values, converted, count);
                (void)AddPamIntegerConstantSelectorZero(converted, 512, converted, count);
                std::int32_t next = 0;
                for (std::int32_t column = 0; column < width; ++column) {
                    const std::int32_t index = add32(rowStart, column);
                    if (ordinary(channels[channel], index)) {
                        std::int32_t value = word(channels[channel], scaleOffset(index));
                        if (load<std::uint32_t>(weights, static_cast<std::int64_t>(next) * 4) != 0)
                            value = add32(value, converted[next]);
                        ++next;
                        if (maximum < value)
                            maximum = value;
                    }
                }
            } else {
                const std::int32_t anchor = word(g, 0x6450);
                for (std::int32_t column = 0; column < width; ++column) {
                    if (ordinary(g, physical)) {
                        void* const current = channels[channel];
                        const void* record = recordAt(current, physical);
                        std::int32_t value = -100;
                        if (recordPeakBits(record) != 0) {
                            const float logarithm = ComputeScalarLogarithmSse(recordPeak(record), logError);
                            const float scaled = mulFloat(logarithm, floatFromBits(0x40f6384fu));
                            const float base = subFloat(addFloat(integerFloat(anchor),
                                                               floatFromBits(0x428aaa30u)),
                                                        floatFromBits(0x41200000u));
                            std::int32_t limit = ceilInteger(subFloat(base, scaled));
                            const std::int32_t before = word(current, scaleOffset(physical));
                            if (before <= limit)
                                limit = before;
                            store(current, scaleOffset(physical), limit);
                            value = add32(ceilInteger(subFloat(scaled, floatFromBits(0x428aaa30u))), limit);
                        }
                        if (maximum < value)
                            maximum = value;
                    }
                    physical = add32(physical, 1);
                }
            }
            g = channels[channel];
            physical = add32(physical, sub32(word(g, 0x6060), width));
        }
        store(g, 0x6454, maximum);
        g = channels[channel];
        if (word(g, 0x6450) < add32(maximum, 10))
            store(g, 0x6450, add32(maximum, 10));
    }

    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        void* const original = channels[channel];
        std::int32_t anchor = word(original, 0x6450);
        // 409AD0..409B07 clamps the native initial anchor to [-100, 155].
        const std::int32_t maximumAnchor = 0x9B;
        if (anchor < -100) {
            anchor = -100;
            store(original, 0x6450, anchor);
        } else if (anchor > maximumAnchor) {
            anchor = maximumAnchor;
            store(original, 0x6450, anchor);
        }
        std::int32_t physical = 0;
        for (std::int32_t row = 0; row < word(channels[channel], 0x56f0); ++row) {
            for (std::int32_t column = 0; column < word(channels[channel], 0x6064); ++column) {
                if (ordinary(channels[channel], physical)) {
                    const std::int32_t value = word(original, scaleOffset(physical));
                    if (value < sub32(anchor, 155))
                        store(original, scaleOffset(physical), sub32(anchor, 155));
                    else if (add32(anchor, 90) < value)
                        store(original, scaleOffset(physical), add32(anchor, 90));
                }
                physical = add32(physical, 1);
            }
            physical = add32(physical, sub32(word(channels[channel], 0x6060),
                                             word(channels[channel], 0x6064)));
        }
    }
}

std::int32_t ComputePamSlotBudgetLimit(void* g, ScalarLogErrorHandler logError)
{
    alignas(16) float thresholds[52];
    alignas(16) std::int32_t converted[52];
    std::int32_t bound = 512;
    std::int32_t rowStart = 0;
    for (std::int32_t row = 0; row < word(g, 0x56f0); ++row) {
        const std::int32_t width = word(g, 0x6064);
        std::int32_t count = 0;
        for (std::int32_t column = 0; column < width; ++column) {
            const std::int32_t index = add32(rowStart, column);
            if (ordinary(g, index)) {
                const void* const record = recordAt(g, index);
                float value = floatFromBits(0x44000010u);
                if (recordPeakBits(record) != 0) {
                    value = ComputeScalarLogarithmSse(recordPeak(record), logError);
                    value = addFloat(subFloat(mulFloat(value, floatFromBits(0x40f6384fu)),
                                               floatFromBits(0x428aaa30u)),
                                     floatFromBits(0x44802000u));
                }
                thresholds[count++] = value;
            }
        }
        (void)ConvertPamFloatsToIntegersSelectorZero(thresholds, converted, count);
        std::int32_t next = 0;
        for (std::int32_t column = 0; column < word(g, 0x6064); ++column) {
            const std::int32_t index = add32(rowStart, column);
            if (ordinary(g, index)) {
                const std::int32_t difference = sub32(word(g, 0x6450), word(g, scaleOffset(index)));
                const std::int32_t candidate = add32(sub32(difference, converted[next++]), 0x400);
                std::int32_t smaller = candidate < bound ? candidate : bound;
                bound = add32(difference, 100);
                if (smaller <= bound)
                    bound = smaller;
            }
        }
        rowStart = add32(rowStart, add32(width, sub32(word(g, 0x6060), word(g, 0x6064))));
    }
    const std::int32_t anchorBound = add32(word(g, 0x6450), 100);
    return bound < anchorBound ? bound : anchorBound;
}

std::uint32_t AdjustPamExhaustedChannel(void* g, std::int32_t increment,
                                       std::int32_t offset, ScalarLogErrorHandler logError)
{
    const std::int32_t anchor = word(g, 0x6450);
    const std::int32_t cap = add32(sub32(anchor, offset), 100);
    std::int32_t previousPositive = 0;
    std::int32_t physical = 0;
    std::uint32_t needsMore = 0;
    for (std::int32_t row = 0; row < word(g, 0x56f0); ++row) {
        std::int32_t column = 0;
        for (; column < word(g, 0x6064); ++column) {
            if (ordinary(g, physical)) {
                const void* const record = recordAt(g, physical);
                std::int32_t limit = 512;
                if (recordPeak(record) != 0.0f) {
                    const float logarithm = ComputeScalarLogarithmSse(recordPeak(record), logError);
                    limit = sub32(0, ceilInteger(subFloat(mulFloat(logarithm, floatFromBits(0x40f6384fu)),
                                                          floatFromBits(0x428aaa30u))));
                }
                const std::int32_t candidate = add32(sub32(limit, offset), anchor);
                const std::int32_t maximum = candidate < cap ? candidate : cap;
                std::int32_t minimumPrevious = word(g, scaleOffset(previousPositive));
                for (std::int32_t prior = previousPositive; prior < physical; prior = add32(prior, 1)) {
                    if (ordinary(g, prior)) {
                        std::int32_t value = word(g, scaleOffset(prior));
                        if (sub32(value, word(g, scaleOffset(physical))) > 60) {
                            value = add32(word(g, scaleOffset(physical)), 60);
                            store(g, scaleOffset(prior), value);
                        }
                        if (value < minimumPrevious)
                            minimumPrevious = value;
                    }
                }
                std::int32_t value = add32(minimumPrevious, 60);
                if (maximum < value)
                    value = maximum;
                if (word(g, scaleOffset(physical)) < value) {
                    const std::int32_t step = add32(word(g, scaleOffset(physical)), increment);
                    if (step < value) {
                        needsMore = 1;
                        value = step;
                    }
                    store(g, scaleOffset(physical), value);
                    store(g, 0x6270 + static_cast<std::int64_t>(physical) * 4, std::int32_t{1});
                }
                if (recordPeak(record) > 0.0f)
                    previousPositive = physical;
            }
            physical = add32(physical, 1);
        }
        physical = add32(physical, sub32(word(g, 0x6060), word(g, 0x6064)));
    }
    return needsMore;
}

std::int32_t ComputePamValueLimit(const void* encoding, const void* record,
                                  unsigned char direction, std::uint32_t mode,
                                  ScalarLogErrorHandler logError)
{
    if (!(load<float>(record, 0x24) > 0.0f))
        return 1000;
    const float input = load<float>(load<const void*>(record, 0x10),
                                    static_cast<std::int64_t>(word(record, 8)) * 4);
    float scaled;
    if (mode == 0x20u) {
        const float transformed = exponentTableValue(input);
        scaled = direction != 0 ? addFloat(transformed, floatFromBits(0x3c23d70au))
                                : subFloat(transformed, floatFromBits(0x3c23d70au));
        scaled = mulFloat(scaled, floatFromBits(0x40800000u));
    } else {
        const float logarithm = ComputeScalarLogarithmSse(input, logError);
        scaled = mulFloat(logarithm, floatFromBits(direction != 0 ? 0x40b8aef5u : 0x40b8a581u));
    }
    const float rounded = std::floor(subFloat(floatFromBits(0xc0800061u), scaled));
    const std::int32_t converted = detail::TruncateFloatToInt32(rounded);
    return add32(converted, word(encoding, 0x3c8));
}

void AdjustPamValueDifferences(std::int32_t count, std::int32_t* values,
                               std::int32_t* changedFlags, void* channel,
                               const unsigned char* keys, std::uint32_t mode,
                               ScalarLogErrorHandler logError)
{
    std::int32_t remainingPasses = 500;
    for (;;) {
        std::int32_t maximum = -10000;
        std::int32_t minimum = 10000;
        for (std::int32_t i = 0; i < count; ++i) {
            if (maximum < values[i]) maximum = values[i];
            if (values[i] < minimum) minimum = values[i];
        }
        const std::int32_t spread = sub32(sub32(maximum, minimum), 60);
        if (spread <= 0)
            return;
        --remainingPasses;
        const std::int32_t activeCount = sub32(count, 1);
        if (activeCount <= 0)
            return;
        const std::int32_t upper = add32(spread, minimum);
        const std::int32_t lower = sub32(maximum, spread);
        auto evaluate = [&](unsigned char key, unsigned char direction) {
            return ComputePamValueLimit(static_cast<unsigned char*>(channel) + 0x6088,
                                         recordAt(channel, key), direction, mode, logError);
        };
        bool changed = false;
        for (std::int32_t i = 0; i < activeCount; ++i) {
            const std::int32_t before = values[i];
            if (before < upper || before > lower) {
                const std::int32_t limit = evaluate(keys[i], 1);
                const std::int32_t after = values[i];
                if (after < limit) {
                    std::int32_t candidate = limit < upper ? limit : upper;
                    if (candidate <= after) candidate = after;
                    values[i] = lower < candidate ? lower : candidate;
                    changedFlags[i] = 1;
                    changed = true;
                }
            }
        }
        for (std::int32_t i = 0; i < activeCount; ++i) {
            if (values[i] >= upper && values[i] <= lower)
                continue;
            bool active = true;
            for (std::int32_t prior = sub32(i, 1); prior >= 0; prior = sub32(prior, 1)) {
                if (!active) break;
                const std::int32_t saved = values[prior];
                const std::int32_t limit = evaluate(keys[prior], 0);
                const std::int32_t current = values[i];
                active = saved <= limit;
                if (add32(saved, 60) < current) {
                    values[i] = add32(saved, 60);
                    changedFlags[i] = 1;
                    changed = true;
                } else if (add32(current, 60) < saved) {
                    values[prior] = add32(current, 60);
                    changedFlags[prior] = 1;
                    changed = true;
                }
            }
            active = true;
            for (std::int32_t next = add32(i, 1); next < count; next = add32(next, 1)) {
                if (!active) break;
                const std::int32_t saved = values[next];
                const std::int32_t limit = evaluate(keys[next], 0);
                const std::int32_t current = values[i];
                active = saved <= limit;
                if (add32(saved, 60) < current) {
                    values[i] = add32(saved, 60);
                    changedFlags[i] = 1;
                    changed = true;
                } else if (add32(current, 60) < saved) {
                    values[next] = add32(current, 60);
                    changedFlags[next] = 1;
                    changed = true;
                }
            }
        }
        if (!changed || remainingPasses <= 0)
            return;
    }
}

}  // namespace catb::aac::recovered
