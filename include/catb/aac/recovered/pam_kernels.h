#ifndef CATB_AAC_RECOVERED_PAM_KERNELS_H
#define CATB_AAC_RECOVERED_PAM_KERNELS_H

#include <cstdint>

namespace catb::aac::recovered {

struct PamScaleClassTableBindings {
    const std::int32_t* bitRateThresholds; // Original table: 0x180637BB0, entries 0..29
    float midpointMultiplier;              // Original value: 0x180636920
    float lowerClassAdjustmentMultiplier;  // Original value: 0x1806372B4
    float requestedClassMultiplier;        // Original value: 0x1806374B4
};

// bitRateThresholds must provide readable entries 0..29. The function retains
// the original signed comparisons, 32-bit wrapped arithmetic, SSE operations,
// and scaleOut-before-classOut write order. No pointer or domain guards are added.
void ComputePamScaleAndClass(
    int bitRate,
    int lowerClass,
    int upperClass,
    int requestedClass,
    float* scaleOut,
    int* classOut,
    const PamScaleClassTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
