#ifndef CATB_AAC_RECOVERED_ANALYSIS_INITIALIZATION_H
#define CATB_AAC_RECOVERED_ANALYSIS_INITIALIZATION_H

#include "analysis_window.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct AnalysisPlanHolder {
    void* plan;
    void* workspace;
};

// Original 0x1801E78D0: all seven observed workspace-query slots point here.
// Null plan/output gives -8, a non-5 kind gives -17; positive plan +0x18 gets
// 64 extra bytes for the executor's alignment, with low-32-bit addition.
std::int32_t QueryAnalysisPlanWorkspace(
    const void* plan, std::int32_t* workspaceBytes);

struct AnalysisInitializationBindings {
    void* (*allocateHolder)(std::size_t bytes);
    void (*releaseHolder)(void* holder, std::size_t bytes);

    // Original 1E4B10 dispatcher call shape: (&holder.plan, exponent, 8, 1).
    // This boundary selects/constructs the actual numerical backend plan.
    std::int32_t (*initializePlan)(void** plan, std::uint32_t exponent,
                                   std::int32_t option, std::int32_t hint);
    void (*releasePlan)(void* plan);
    void* (*allocateWorkspace)(std::int32_t bytes);
    void (*releaseWorkspace)(void* workspace);

    // Captured 0x180635B7C=0x3F800000 and 0x1806372A8=0x40000000.
    float normalizationNumerator = 1.0f;
    float zeroNormalizationNumerator = 2.0f;
    // Original 605CDC boundary, needed only when the first quotient equals zero.
    // The native 1.0f / uint32 length >=32 cannot reach it; no host math identity
    // is assigned to that helper for explicitly replaced constants.
    float (*finishZeroNormalization)(float value) = nullptr;
};

// Original 46C380 / 46C500. Create initializes both pointer slots, builds with
// fixed options 8/1, queries workspace, and preserves native cleanup order.
// A null workspace allocation alone does not make Create fail.
AnalysisPlanHolder* CreateAnalysisPlanHolder(
    std::uint32_t exponent, std::uint32_t family,
    const AnalysisInitializationBindings& bindings);
void DestroyAnalysisPlanHolder(
    AnalysisPlanHolder* holder, const AnalysisInitializationBindings& bindings);

// Original 4B1860: state +8 exponent word, +0x0C complex length, +0x10 holder.
// Valid existing state storage and reached allocation/plan bindings are required.
// Count is stored before power-of-two validation; failure does not restore old
// state or clear the old holder. The same-count early return is preserved.
std::uint32_t InitializeAnalysisComplexState(
    void* state, std::uint32_t complexLength,
    const AnalysisInitializationBindings& bindings);

// Original 46B160. Looks up original captured coefficients, initializes the
// embedded complex state for length/2, then stores a float bit pattern at +0x28.
// Coefficient/complex-init failures return 0x73697A65; backend status is not
// propagated. This does not initialize window history, channel metadata or CPU
// selectors. Value-initialize storage before its first use.
std::uint64_t InitializeAnalysisTransformDescriptor(
    AnalysisTransformDescriptor* descriptor, std::uint32_t sampleCount,
    const AnalysisInitializationBindings& bindings);

}  // namespace catb::aac::recovered

#endif
