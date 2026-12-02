#ifndef CATB_AAC_RECOVERED_PAM_LOOP_H
#define CATB_AAC_RECOVERED_PAM_LOOP_H

#include "encoder_flow.h"
#include "pam_quantization.h"
#include "scalar_logarithm.h"

#include <cstdint>

namespace catb::aac::recovered {

struct PamLoopConstants {
    float groupTargetRatio;
    float stabilityRatio;
    float stepRatio;
};

const PamLoopConstants& NativePamLoopConstants() noexcept;

// Channel preparation, key/row routing, selector-zero numerical operations,
// scale feedback and complete candidate cost/group production are direct calls
// into recovered implementations. Channel preparation uses the documented
// finite-input domain of InitializePamChannel, with its auxiliary magnitude
// branch bound from owner+340 and its field-08 reducer kept scalar.
// logErrorHandler supplies the host policy only for scalar-log error inputs;
// scaledBlock selects the captured conversion policy. Neither replaces math.
struct PamLoopBindings {
    ScalarLogErrorHandler logErrorHandler;
    PamScaledBlockBindings scaledBlock;
    EncoderErrorFactory createError;
};

// Original 3E92E0: prepare G from each work descriptor, evaluate candidates,
// adjust scale anchors against frame/group limits, normalize and publish E.
// owner is the native owner storage with T/G/E tables; workTable is the same
// core+110 table passed by EncoderStepSequence; budgetState is its third arg.
// Supported storage contract: 1..8 channels, <=120 entries in each temporary
// plane, <=1024 samples and at most two channels in each element group. These
// are preconditions on the native layouts, not new truncation/size fallbacks.
// Return value is null on success or a host error for a null owner, an active-
// channel scale anchor outside the recovered quotient plane, or an adjustment
// whose next anchor would leave that plane; invalid next anchors are not stored.
void* RunPamLoop(void* owner, void* const* workTable, void* budgetState,
                 const PamLoopBindings& bindings,
                 const PamLoopConstants& constants);
void* RunPamLoop(void* owner, void* const* workTable, void* budgetState,
                 const PamLoopBindings& bindings);

}  // namespace catb::aac::recovered

#endif
