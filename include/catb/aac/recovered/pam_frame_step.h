#ifndef CATB_AAC_RECOVERED_PAM_FRAME_STEP_H
#define CATB_AAC_RECOVERED_PAM_FRAME_STEP_H

#include "pam_channel_tools.h"
#include "pam_frame_budget.h"
#include "pam_loop.h"

#include <cstdint>

namespace catb::aac::recovered {

struct PamFrameStepBindings {
    PamChannelToolBindings channelTools;
    PamFrameBudgetBindings frameBudget;
    PamLoopBindings loop;
    EncoderErrorFactory createError;
    EncoderErrorReporter reportError;
};

// Native 3D40D0 dispatch: after channel/element processing and frame-budget
// construction, mode 0x20 selects RunPamLoop and all other admitted native
// classes select the optimized 3E7AE0 search using model floats at core config
// +0x19C/+0x1A0. The latter is limited here to the independent mono/stereo path.
void* ProcessPamFrameStepSelectorZero(
    void* instance, std::int32_t initialBits,
    const PamFrameStepBindings& bindings);

// Original 3D40D0 restricted to instance+110 == 0x20. Other classes receive
// the explicit standalone admission error instead of an optimized dispatch.
void* ProcessPamFrameStepMode20(
    void* instance, std::int32_t initialBits,
    const PamFrameStepBindings& bindings);

void RunPamFrameStepMode20(
    void* instance, std::int32_t initialBits,
    const PamFrameStepBindings& bindings);

}  // namespace catb::aac::recovered

#endif
