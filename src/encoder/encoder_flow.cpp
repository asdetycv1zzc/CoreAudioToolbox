#include "encoder_flow.h"

#include "aac_frame_processing.h"
#include "bitstream_encoder_state.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(int) == 4);
static_assert(sizeof(unsigned short) == 2);

constexpr char kEncoderSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\aacencifc.c";

template <typename T>
T loadValue(const unsigned char* address)
{
    T value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

template <typename T>
void storeValue(unsigned char* address, T value)
{
    std::memcpy(address, &value, sizeof(value));
}

}  // namespace

void* ProcessAacFrameSelectorZero(
    void* encoderInstance,
    void* inputBuffer,
    const EncoderFrameBindings& bindings)
{
    if (encoderInstance == nullptr) {
        return bindings.createError(kEncoderSource, 0x2ba, nullptr,
                                    "invalid procedure parameters");
    }

    auto* const instance = static_cast<unsigned char*>(encoderInstance);
    const auto incremented = loadValue<std::uint32_t>(instance + 0x74) + 1u;
    storeValue(instance + 0x74, incremented);
    auto* const writeTarget = loadValue<unsigned char*>(instance);
    const unsigned int option = instance[0x160];
    const auto frameCount = loadValue<std::uint32_t>(instance + 0x74);
    storeValue(writeTarget + 0x284, frameCount);

    if (loadValue<std::uint32_t>(instance + 0x74) ==
        static_cast<std::uint32_t>(loadValue<unsigned short>(instance + 0x12c))) {
        ConfigureBitstreamEncoderRangesSelectorZero(
            loadValue<void*>(instance + 0x18),
            loadValue<int>(instance + 0x78),
            loadValue<int>(instance + 0xdc),
            loadValue<std::uint32_t>(instance + 0x124));
    }

    if (inputBuffer == nullptr)
        inputBuffer = loadValue<void*>(instance + 0x60);

    const int argument6 = loadValue<int>(instance + 0x11c);
    void* const state = loadValue<void*>(instance + 0x10);
    void* const context = loadValue<void*>(instance);
    const int argument5 = loadValue<int>(instance + 0x110);
    const AacFrameProcessingBindings analysisBindings = {
        bindings.createError, bindings.reportError, bindings.pamCpuSelector};
    void* const result = ProcessAacAnalysisFrameSelectorZero(
        context, state, static_cast<const float*>(inputBuffer),
        static_cast<std::uint8_t>(option), argument5,
        static_cast<std::uint32_t>(argument6), analysisBindings);
    if (result != nullptr)
        return bindings.reportError(kEncoderSource, 0x2eb, nullptr, result);
    return nullptr;
}

void EncodeAacFrame(
    void* encoderInstance,
    void* inputBuffer,
    const EncoderFrameBindings& bindings)
{
    (void)ProcessAacFrameSelectorZero(encoderInstance, inputBuffer, bindings);
}

void ProcessEntries(
    unsigned char* context,
    unsigned char* entries,
    int mode,
    EntryProcessor processEntry)
{
    if (loadValue<int>(entries + 0xc) <= 0)
        return;

    int index = 0;
    unsigned char* entry = entries + 0x90;
    unsigned char* pair = context + 0x158;
    do {
        const int subCount = loadValue<int>(entry - 0x7c);
        if (subCount > 0) {
            void* firstTarget;
            void* secondTarget;
            if (mode == 2) {
                firstTarget = loadValue<void*>(pair);
                secondTarget = loadValue<void*>(pair + 8);
            } else {
                firstTarget = loadValue<void*>(context + 0x148);
                secondTarget = loadValue<void*>(context + 0x150);
            }

            void* const firstArgument3 = loadValue<void*>(entry - 8);
            unsigned char* const firstSubrecord =
                entry - 0x74 + static_cast<long long>(subCount - 1) * 0x30;
            const int firstArgument2 = loadValue<int>(entry - 0xc);
            const int firstArgument6 = loadValue<int>(entry - 0x78);
            const int firstArgument5 = loadValue<int>(entry - 0x10);
            processEntry(firstTarget, firstArgument2, firstArgument3, entry,
                         firstArgument5, firstArgument6, firstSubrecord, entry + 0x30);

            if (secondTarget != firstTarget) {
                const std::uint32_t secondIndexBits =
                    static_cast<std::uint32_t>(loadValue<int>(entry - 0x7c)) - 1u;
                void* const secondArgument3 = loadValue<void*>(entry - 8);
                const std::int64_t secondIndex = secondIndexBits < 0x80000000u
                    ? static_cast<std::int64_t>(secondIndexBits)
                    : static_cast<std::int64_t>(secondIndexBits) - 0x100000000LL;
                auto* const secondSubrecord = reinterpret_cast<unsigned char*>(
                    reinterpret_cast<std::uintptr_t>(entry - 0x74) +
                    static_cast<std::uint64_t>(secondIndex) * 0x30u);
                const int secondArgument2 = loadValue<int>(entry - 0xc);
                const int secondArgument6 = loadValue<int>(entry - 0x78);
                const int secondArgument5 = loadValue<int>(entry - 0x10);
                processEntry(secondTarget, secondArgument2, secondArgument3, entry,
                             secondArgument5, secondArgument6, secondSubrecord, entry + 0x30);
            }
        }

        ++index;
        entry += 0xe0;
        pair += 0x10;
    } while (index < loadValue<int>(entries + 0xc));
}

}  // namespace catb::aac::recovered
