#ifndef CATB_AAC_RECOVERED_PAM_FRAME_BUDGET_H
#define CATB_AAC_RECOVERED_PAM_FRAME_BUDGET_H

#include "encoder_flow.h"

#include <cstdint>

namespace catb::aac::recovered {

struct PamFrameBudgetBindings {
    // The native function reads this shadow-slot value if a type-2 element
    // needs a previous channel before a type-0/1/3 element has written one, or
    // if an unsupported window selector leaves the aliased output slot untouched.
    // Its original caller does not initialize that slot; this is an explicit
    // host value, not a recovered fifth-argument alias or a default.
    std::int32_t initialChannelScratch;
    EncoderErrorFactory createErrorInfo;
};

// Mirrors 0x1803E5FC0's channel-element payload-cost helper. data is the
// byte record loaded by the native caller from channelState+0xBC0.
std::int32_t CalculatePamChannelElementBits(const unsigned char* data) noexcept;

// Mirrors 0x1803F2C30. The native fifth stack argument is retained as
// unusedStackValue; initialBits is the sixth stack argument. The extra bindings
// normalize the otherwise-uninitialized channel home slot for type-2-first
// inputs and provide the original typed error-factory boundary. Cost helpers
// 0x1803E5FC0, 0x1803E6450 and 0x1803E6270 are recovered in this implementation;
// 0x1803F57C0 and 0x180406180 reuse their existing recovered implementations.
//
// For 0x1803E6270 table reads, the captured scale-factor lengths are addressable
// for signed indices -60..60. The native code has no bounds guard; callers must
// provide indices within the captured storage range for this standalone binding.
void* ComputeFrameBitBudget(
    unsigned char* encoderState,
    unsigned char** channelStates,
    const unsigned char* frameInformation,
    const std::int32_t* windowTypeSource,
    std::int32_t unusedStackValue,
    std::int32_t initialBits,
    const PamFrameBudgetBindings& bindings);

}  // namespace catb::aac::recovered

#endif
