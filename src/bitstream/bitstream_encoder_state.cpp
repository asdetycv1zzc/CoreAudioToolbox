#include "bitstream_encoder_state.h"

#include "bit_reservoir.h"
#include "pam_scalar_math.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {

struct OwnedBitstreamEncoderState {
    unsigned char* nativeView = nullptr;
    BitstreamElementRecord** elements = nullptr;
    BitstreamElementRecord* elementStorage = nullptr;
    float* ratioTables[2]{};
    BitReservoirState* reservoir = nullptr;
    BitWriterState* writer = nullptr;
    unsigned int* words = nullptr;
};

namespace {

constexpr std::size_t kAlignment = 16;
constexpr char kNativeSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_enc.c";

template <class T>
T read(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset, sizeof(value));
    return value;
}

template <class T>
void write(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

template <class T>
T* allocate(std::size_t bytes, bool clear = false) noexcept
{
    void* allocation = ::operator new(bytes, std::align_val_t{kAlignment}, std::nothrow);
    if (allocation == nullptr)
        return nullptr;
    T* const objects = ::new (allocation) T[bytes / sizeof(T)];
    if (clear)
        std::memset(objects, 0, bytes);
    return objects;
}

template <class T>
void release(T* allocation) noexcept
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

void* allocateReservoir(unsigned long long count, unsigned long long bytes) noexcept
{
    // The recovered reservoir constructor requests exactly calloc(1, 0x38).
    if (count != 1 || bytes != sizeof(BitReservoirState))
        return nullptr;
    return allocate<BitReservoirState>(sizeof(BitReservoirState), true);
}

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void destroy(OwnedBitstreamEncoderState* owner) noexcept
{
    if (owner == nullptr)
        return;
    release(owner->elementStorage);
    release(owner->elements);
    release(owner->ratioTables[0]);
    release(owner->ratioTables[1]);
    release(owner->words);
    release(owner->writer);
    release(owner->reservoir);
    release(owner->nativeView);
    delete owner;
}

void* nativeError(FrameAssemblyErrorFactory createError, int line,
                  const char* message) noexcept
{
    return createError(kNativeSource, line, nullptr, message);
}

void* unsupported(FrameAssemblyErrorFactory createError, const char* message) noexcept
{
    return createError("recovered/bitstream_encoder_state", 0,
                       "CreateOwnedBitstreamEncoderState", message);
}

const char* invalidInput(const BitstreamEncoderParameters& parameters,
                         const BitstreamEncoderLayout& layout) noexcept
{
    if (parameters.frameLength != 1024)
        return "unsupported frameLength (requires 1024)";
    if (parameters.field0DCValue <= 0)
        return "unsupported nonpositive field0DCValue";
    if (parameters.wordOption > 3)
        return "unsupported wordOption";
    if (layout.channelCount < 1 || layout.channelCount > 8)
        return "unsupported channelCount (requires 1..8)";
    if (layout.elementCount < 1 || layout.elementCount > 8 || layout.elements == nullptr)
        return "unsupported element table (requires 1..8 records)";
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        if (layout.elements[index] == nullptr)
            return "null element record";
        const std::int32_t type = layout.elements[index]->type;
        if (type < 0 || (type > 3 && type != 5))
            return "unsupported element type";
    }
    return nullptr;
}

void initializeRatioTables(OwnedBitstreamEncoderState& owner) noexcept
{
    // Original 4060D0 selectors zero and two. Every float is captured as the
    // immediate DWORD in the original C; no interpolated defaults are used.
    const std::uint32_t primary[8] = {
        0x3e4ccccdU, 0x3f733333U, 0x3d4ccccdU, 0x3f333333U,
        0x3dcccccdU, 0x3f733333U, 0xbd23d70aU, 0x3ecccccdU};
    const std::uint32_t secondary[8] = {
        0x3dcccccdU, 0x3f400000U, 0x3d4ccccdU, 0x3f19999aU,
        0x3d4ccccdU, 0x3f400000U, 0xbca3d70aU, 0x3f000000U};
    for (std::size_t index = 0; index < 8; ++index) {
        owner.ratioTables[0][index] = floatFromBits(primary[index]);
        owner.ratioTables[1][index] = floatFromBits(secondary[index]);
    }
}

void initializeWriter(BitWriterState& writer, unsigned int* words,
                       std::int32_t capacityBits) noexcept
{
    // Original 3F3570 initializes only these members of its 0x28 allocation.
    writer.words = words;
    std::memset(writer.reserved08, 0, sizeof(writer.reserved08));
    writer.bitPosition = 0;
    writer.chunkEnd = capacityBits;
    writer.feedbackRemaining = 0;
    writer.reserved14[0] = 0;
    // Actual setter 3F3630(0): byte +14 zero, DWORD +18 zero.
    writer.reserved14[0] = 0;
    writer.feedbackRemaining = 0;
    // Actual setters 3F3790(0x8005,0x8000), then 3F3780(0).
    writer.feedbackPoly = 0x8005;
    writer.feedbackTaps = 0x8000;
    writer.feedbackState = 0;
}

int sampleRateIndex(std::int32_t sampleRate) noexcept
{
    // Original 6372B8..6372E7, in its original index order.
    const std::int32_t rates[12] = {
        0x17700, 0x15888, 0xfa00, 0xbb80, 0xac44, 0x7d00,
        0x5dc0, 0x5622, 0x3e80, 0x2ee0, 0x2b11, 0x1f40};
    for (int index = 0; index < 12; ++index) {
        if (sampleRate == rates[index])
            return index;
    }
    return -1;
}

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

}  // namespace

void* CreateOwnedBitstreamEncoderState(
    OwnedBitstreamEncoderState** out,
    const BitstreamEncoderParameters& parameters,
    const BitstreamEncoderLayout& layout,
    FrameAssemblyErrorFactory createError) noexcept
{
    if (out == nullptr)
        return unsupported(createError, "null output pointer");
    if (const char* message = invalidInput(parameters, layout))
        return unsupported(createError, message);
    const int rateIndex = sampleRateIndex(parameters.sampleRate);
    if (rateIndex < 0)
        return nativeError(createError, 0x116, "invalid sample rate");
    OwnedBitstreamEncoderState* owner = new (std::nothrow) OwnedBitstreamEncoderState;
    if (owner == nullptr)
        return nativeError(createError, 0xf0, "out of memory");
    owner->nativeView = allocate<unsigned char>(kBitstreamEncoderNativeBytes, true);
    owner->ratioTables[0] = allocate<float>(8 * sizeof(float), true);
    owner->ratioTables[1] = allocate<float>(8 * sizeof(float), true);
    if (owner->nativeView == nullptr || owner->ratioTables[0] == nullptr ||
        owner->ratioTables[1] == nullptr) {
        destroy(owner);
        return nativeError(createError, 0xf0, "out of memory");
    }
    initializeRatioTables(*owner);
    unsigned char* const state = owner->nativeView;
    write(state, 0, parameters.field0Value);
    write(state, 4, parameters.sampleRate);
    write(state, 8, std::int32_t{-1});
    write(state, 0x4b0, parameters.field4B0Value);
    write(state, 0x360, parameters.wordOption);
    write(state, 0x370, owner->ratioTables[0]);
    write(state, 0x378, owner->ratioTables[1]);
    write(state, 8, static_cast<std::int32_t>(rateIndex));
    write(state, 0x368, std::uint8_t{1});
    write(state, 0x358, parameters.field358Value);
    write(state, 0x35c, layout.channelCount);
    std::memcpy(state + 0x10, &layout, sizeof(layout));

    owner->elements = allocate<BitstreamElementRecord*>(
        static_cast<std::size_t>(layout.elementCount) * sizeof(BitstreamElementRecord*), true);
    if (owner->elements == nullptr) {
        destroy(owner);
        return nativeError(createError, 0x129, "out of memory");
    }
    owner->elementStorage = allocate<BitstreamElementRecord>(
        static_cast<std::size_t>(layout.elementCount) * sizeof(BitstreamElementRecord));
    if (owner->elementStorage == nullptr) {
        destroy(owner);
        return nativeError(createError, 0x132, "out of memory");
    }
    write(state, 0x20, owner->elements);
    std::uint32_t frameTotalBits = 0;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        owner->elements[index] = owner->elementStorage + index;
        std::memcpy(owner->elements[index], layout.elements[index],
                    sizeof(BitstreamElementRecord));
        if (layout.elements[index]->type == 0)
            frameTotalBits += 0x1800U;
        else if (layout.elements[index]->type == 1)
            frameTotalBits += 0x3000U;
    }
    write(state, 0x484, frameTotalBits);

    BitReservoirInitialization reservoirParameters{};
    reservoirParameters.numerator = parameters.field0DCValue;
    reservoirParameters.denominator = parameters.field0DCValue;
    reservoirParameters.channelCount = layout.channelCount;
    reservoirParameters.frameTotal = static_cast<std::int32_t>(frameTotalBits);
    reservoirParameters.sampleRate = parameters.sampleRate;
    reservoirParameters.frameLength = parameters.frameLength;
    reservoirParameters.mode = parameters.wordOption;
    reservoirParameters.initialValue = parameters.field0Value;
    void* reservoir = nullptr;
    void* error = InitializeBitReservoirState(
        &reservoir, reservoirParameters, &allocateReservoir, createError);
    owner->reservoir = static_cast<BitReservoirState*>(reservoir);
    if (error != nullptr) {
        destroy(owner);
        return error;
    }
    if (owner->reservoir == nullptr) {
        destroy(owner);
        return nativeError(createError, 0xf0, "out of memory");
    }
    write(state, 0x460, owner->reservoir);
    if (owner->reservoir->field_00 == 0)
        write(state, 0x369, std::uint8_t{1});
    write(state, 0x47c, parameters.field488Value);
    write(state, 0x488, parameters.field488Value);
    write(state, 0x4a0, std::int32_t{1});
    write(state, 0x49c, std::int32_t{0});
    write(state, 0x48c, std::int32_t{1});
    write(state, 0x489, std::uint8_t{0});

    const std::uint32_t capacityBits = frameTotalBits + 1000U;
    const std::size_t wordCount = (static_cast<std::size_t>(capacityBits) + 31U) / 32U;
    owner->writer = allocate<BitWriterState>(sizeof(BitWriterState));
    owner->words = allocate<unsigned int>(wordCount * sizeof(unsigned int), true);
    if (owner->writer == nullptr || owner->words == nullptr) {
        destroy(owner);
        return nativeError(createError, 0x17c, "out of memory");
    }
    initializeWriter(*owner->writer, owner->words, static_cast<std::int32_t>(capacityBits));
    write(state, 0x4a8, owner->writer);
    std::int32_t selector;
    switch (parameters.wordOption) {
    case 0: selector = 0; break;
    case 1: selector = 2; break;
    case 2: selector = 1; break;
    case 3: selector = 3; break;
    default:
        destroy(owner);
        return unsupported(createError, "unsupported wordOption");
    }
    write(state, 0x364, selector);
    ConfigureBitstreamEncoderRangesSelectorZero(
        state, parameters.frameLength, parameters.field0DCValue, parameters.field124Value);
    *out = owner;
    return nullptr;
}

unsigned char* GetOwnedBitstreamEncoderNativeView(OwnedBitstreamEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->nativeView;
}

const unsigned char* GetOwnedBitstreamEncoderNativeView(
    const OwnedBitstreamEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->nativeView;
}

BitWriterState* GetOwnedBitstreamEncoderBitWriter(OwnedBitstreamEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->writer;
}

const BitWriterState* GetOwnedBitstreamEncoderBitWriter(
    const OwnedBitstreamEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->writer;
}

void DestroyOwnedBitstreamEncoderState(OwnedBitstreamEncoderState* owner) noexcept
{
    destroy(owner);
}

void ConfigureBitstreamEncoderRangesSelectorZero(
    void* nativeView, std::int32_t rate, std::int32_t sampleCount,
    std::uint32_t blockAlign) noexcept
{
    struct Range {
        std::int32_t threshold;
        std::uint32_t lowerBits;
        std::uint32_t upperBits;
    };
    // The bounded native scan compares only rows zero and one, then selects
    // row two. Its raw 0x1769c threshold is retained without rate rounding.
    const Range defaultRanges[3] = {
        {0x3e80, 0x3d4ccccdU, 0x3d4ccccdU},
        {0xfa00, 0x3d4ccccdU, 0x3d4ccccdU},
        {0x27100, 0x3d4ccccdU, 0x3d4ccccdU}};
    const Range selectorOneRanges[3] = {
        {0x3e80, 0x3ca3d70aU, 0x3e2e147bU},
        {0x1769c, 0x3ca3d70aU, 0x3e2e147bU},
        {0x27100, 0x3ca3d70aU, 0x3e75c28fU}};
    const std::int32_t quotient = sampleCount / read<std::int32_t>(nativeView, 0x35c);
    const float ratio = divideFloat(static_cast<float>(rate),
                                    static_cast<float>(read<std::int32_t>(nativeView, 4)));
    const float scaledLength = multiplyFloat(static_cast<float>(sampleCount), ratio);
    const bool selectorOne = read<std::int32_t>(nativeView, 0x364) == 1;
    const Range* const ranges = selectorOne ? selectorOneRanges : defaultRanges;
    std::size_t index = 0;
    while (index < 2 && quotient > ranges[index].threshold)
        ++index;
    const float one = floatFromBits(0x3f800000U);
    const float lowerAdjustment = subtractFloat(one, floatFromBits(ranges[index].lowerBits));
    write(nativeView, 0x454, scaledLength);
    const float lower = multiplyFloat(lowerAdjustment, scaledLength);
    write(nativeView, 0x450, lower);
    const float upper = multiplyFloat(
        addFloat(floatFromBits(ranges[index].upperBits), one), scaledLength);
    const float center = selectorOne
        ? multiplyFloat(addFloat(upper, lower), floatFromBits(0x3f000000U))
        : scaledLength;
    write(nativeView, 0x458, upper);
    write(nativeView, 0x420, center);
    write(nativeView, 0x428, center);
    const float firstInput = divideFloat(ratio, floatFromBits(0xc0a00000U));
    write(nativeView, 0x418, std::uint64_t{0});
    write(nativeView, 0x424, read<std::uint32_t>(nativeView, 0x454));
    const float firstResult = EvaluatePamNormalExpSelectorZero(firstInput);
    const float secondInput = divideFloat(ratio, floatFromBits(0xc3960000U));
    write(nativeView, 0x430, firstResult);
    const float secondResult = EvaluatePamNormalExpSelectorZero(secondInput);
    write(nativeView, 0x42c, scaledLength);
    write(nativeView, 0x438, std::uint64_t{0});
    write(nativeView, 0x434, secondResult);
    // Native 3F3380 resets the cap and clears the adjacent lower bound.
    write(nativeView, 0x444, std::uint64_t{100000});
    write(nativeView, 0x44c, blockAlign != 0 ? blockAlign & 0xfffffff8U : 1000000U);
    write(nativeView, 0x440, std::int32_t{0x28});
}

void UpdateBitstreamEncoderPacketStatisticsSelectorZero(
    void* nativeView, const std::int32_t packetBits,
    const std::int32_t excludedBits) noexcept
{
    // Native C 3F2A50 receives encoder+380. Keep the full encoder offsets here.
    const std::int32_t selector = read<std::int32_t>(nativeView, 0x364);
    const std::uint32_t bitWord = read<std::int32_t>(nativeView, 0x3FC) == 0
        ? static_cast<std::uint32_t>(packetBits)
        : static_cast<std::uint32_t>(packetBits) -
          static_cast<std::uint32_t>(excludedBits);
    std::int32_t bits;
    std::memcpy(&bits, &bitWord, sizeof(bits));
    const float one = floatFromBits(0x3F800000u);  // 180635B7C
    if (static_cast<std::uint32_t>(selector) - 1u < 2u) {
        // The QWORD store clears target +448 as well as resetting cap +444.
        write(nativeView, 0x444, std::uint64_t{100000});
        const std::int32_t countdown = read<std::int32_t>(nativeView, 0x440);
        if (countdown > -2)
            write(nativeView, 0x440, countdown - 1);
        const std::int32_t count = read<std::int32_t>(nativeView, 0x438);
        if (count < 0x25D78) {
            const std::int32_t nextCount = count + 1;
            write(nativeView, 0x438, nextCount);
            const double sum = detail::AddFloat64(
                static_cast<double>(bits), read<double>(nativeView, 0x418));
            write(nativeView, 0x418, sum);
            const double average = detail::DivideFloat64(
                sum, static_cast<double>(nextCount));
            write(nativeView, 0x420, static_cast<float>(average));
            if (nextCount >= 0xD8) {
                const float nextFrame = static_cast<float>(count + 2);
                const float lower = read<float>(nativeView, 0x450);
                const float lowerLimit = multiplyFloat(
                    lower, floatFromBits(0x3F400000u));  // 1806374C4
                const double lowerDeficit = detail::SubtractFloat64(
                    static_cast<double>(multiplyFloat(nextFrame, lower)), sum);
                if (lowerDeficit > static_cast<double>(lowerLimit)) {
                    write(nativeView, 0x448, detail::TruncateFloatToInt32(lowerLimit));
                } else if (lowerDeficit > 0.0) {
                    write(nativeView, 0x448, detail::TruncateDoubleToInt32(lowerDeficit));
                }
                const float upper = read<float>(nativeView, 0x458);
                const float upperLimit = multiplyFloat(
                    upper, floatFromBits(0x3FA66666u));  // 1806374E4
                const double upperDeficit = detail::SubtractFloat64(
                    static_cast<double>(multiplyFloat(nextFrame, upper)), sum);
                if (upperDeficit < static_cast<double>(upperLimit)) {
                    write(nativeView, 0x444, detail::TruncateFloatToInt32(upperLimit));
                } else {
                    // Existing capture 18063B0F8: 00000000 40F86A00 (100000.0).
                    if (upperDeficit < 100000.0)
                        write(nativeView, 0x444, detail::TruncateDoubleToInt32(upperDeficit));
                }
            }
        } else {
            const float smoothing = read<float>(nativeView, 0x434);
            const float average = addFloat(
                multiplyFloat(subtractFloat(one, smoothing), static_cast<float>(bits)),
                multiplyFloat(smoothing, read<float>(nativeView, 0x420)));
            write(nativeView, 0x420, average);
        }
    }
    const float smoothing = read<float>(nativeView, 0x430);
    const float freshWeight = subtractFloat(one, smoothing);
    const std::uint32_t total = read<std::uint32_t>(nativeView, 0x40C) -
        read<std::uint32_t>(nativeView, 0x3CC) + static_cast<std::uint32_t>(bits);
    write(nativeView, 0x410, total);
    write(nativeView, 0x424, addFloat(
        multiplyFloat(static_cast<float>(bits), freshWeight),
        multiplyFloat(smoothing, read<float>(nativeView, 0x424))));
    if (static_cast<std::uint32_t>(selector) - 1u < 2u) {
        // Native rounds freshWeight*half before multiplying the mixed bits.
        const float mixed = multiplyFloat(addFloat(
            static_cast<float>(bits), read<float>(nativeView, 0x420)),
            multiplyFloat(freshWeight, floatFromBits(0x3F000000u)));
        write(nativeView, 0x428, addFloat(
            mixed, multiplyFloat(smoothing, read<float>(nativeView, 0x428))));
    }
}

}  // namespace catb::aac::recovered
