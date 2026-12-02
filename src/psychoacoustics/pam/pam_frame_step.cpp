#include "pam_frame_step.h"

#include "pam_search_channel.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr char kEncoderSource[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\aacencifc.c";
constexpr char kStandaloneSource[] =
    "catb::aac::recovered::RunPamFrameStepMode20";

template <typename T>
T Read(const void* base, std::size_t offset) noexcept
{
    T result;
    std::memcpy(&result, static_cast<const unsigned char*>(base) + offset,
                sizeof(result));
    return result;
}

}  // namespace

static void* ProcessPamFrameStepImpl(
    void* instance, const std::int32_t initialBits,
    const PamFrameStepBindings& bindings, const bool allowOptimizedClass)
{
    if (instance == nullptr) {
        return bindings.createError(kEncoderSource, 0x30C, nullptr,
                                    "invalid procedure parameters");
    }
    const std::int32_t mode = Read<std::int32_t>(instance, 0x110);
    if (mode != 0x20 && !allowOptimizedClass) {
        return bindings.createError(kStandaloneSource, 0, nullptr,
                                    "unsupported frame-step mode 0x%x",
                                    static_cast<unsigned int>(mode));
    }

    auto* core = Read<unsigned char*>(instance, 0);
    void* const configuration = Read<void*>(core, 8);
    void* error = ProcessPamChannelsAndElements(
        Read<const void*>(instance, 0x10),
        reinterpret_cast<void**>(core + 0x110), mode,
        Read<void*>(configuration, 0x190), bindings.channelTools);
    if (error != nullptr) {
        return bindings.reportError(kEncoderSource, 0x31F, nullptr, error);
    }

    // The native reloads core after channel processing and again before PAM.
    core = Read<unsigned char*>(instance, 0);
    error = ComputeFrameBitBudget(
        Read<unsigned char*>(instance, 0x18),
        reinterpret_cast<unsigned char**>(core + 0x110), core + 0x1B0,
        reinterpret_cast<const std::int32_t*>(core + 0x190),
        Read<std::int32_t>(instance, 0x138), initialBits,
        bindings.frameBudget);
    if (error != nullptr) {
        return bindings.reportError(kEncoderSource, 0x32A, nullptr, error);
    }

    core = Read<unsigned char*>(instance, 0);
    if (mode == 0x20) {
        error = RunPamLoop(
            Read<void*>(instance, 8),
            reinterpret_cast<void* const*>(core + 0x110),
            Read<void*>(instance, 0x18), bindings.loop);
    } else {
        void* const configurationTable = Read<void*>(core, 0xD0);
        void* const firstConfiguration = Read<void*>(configurationTable, 0);
        void* const model = Read<void*>(firstConfiguration, 0);
        error = RunPamOptimizedSearchSelectorZero(
            Read<void*>(instance, 8),
            reinterpret_cast<void* const*>(core + 0x110),
            Read<void*>(instance, 0x18), Read<float>(model, 0x19C),
            Read<float>(model, 0x1A0), bindings.loop.logErrorHandler,
            bindings.loop.createError);
    }
    if (error != nullptr) {
        return bindings.reportError(kEncoderSource, 0x353, nullptr, error);
    }
    return nullptr;
}

void* ProcessPamFrameStepSelectorZero(
    void* const instance, const std::int32_t initialBits,
    const PamFrameStepBindings& bindings)
{
    return ProcessPamFrameStepImpl(instance, initialBits, bindings, true);
}

void* ProcessPamFrameStepMode20(
    void* const instance, const std::int32_t initialBits,
    const PamFrameStepBindings& bindings)
{
    return ProcessPamFrameStepImpl(instance, initialBits, bindings, false);
}

void RunPamFrameStepMode20(
    void* instance, std::int32_t initialBits,
    const PamFrameStepBindings& bindings)
{
    (void)ProcessPamFrameStepMode20(instance, initialBits, bindings);
}

}  // namespace catb::aac::recovered
