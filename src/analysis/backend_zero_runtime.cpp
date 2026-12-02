#include "backend_zero_runtime.h"

#include "backend_zero_butterfly.h"
#include "backend_zero_permutation.h"
#include "backend_zero_plan.h"
#include "backend_intermediate_runtime.h"
#include "backend_six_runtime.h"

#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::int32_t kGenericAuxiliarySelector = 0;

void* allocateHolder(std::size_t)
{
    return new (std::nothrow) AnalysisPlanHolder;
}

void releaseHolder(void* holder, std::size_t)
{
    delete static_cast<AnalysisPlanHolder*>(holder);
}

void runForward(float* firstInput, float* secondInput,
                float* firstOutput, float* secondOutput,
                void* plan, void* workspace)
{
    // Original 4B17C0 ignores the dispatched backend status.
    (void)RunBackendVariantZeroPlan(firstInput, secondInput,
        firstOutput, secondOutput, static_cast<ComplexTransformPlan*>(plan),
        workspace, UnscaledMidsizeBackendZeroBindings());
}

}  // namespace

const BackendVariantZeroBindings& UnscaledMidsizeBackendZeroBindings() noexcept
{
    static const BackendVariantZeroBindings bindings = [] {
        BackendVariantZeroBindings value{};
        BindRecoveredBackendZeroPermutations(value);
        value.butterflyStage = BackendZeroButterflyStage;
        // The supported plans take no small/scaled/large/workspace branches.
        return value;
    }();
    return bindings;
}

const AnalysisInitializationBindings&
UnscaledMidsizeAnalysisInitializationBindings() noexcept
{
    static const AnalysisInitializationBindings bindings = [] {
        AnalysisInitializationBindings value{};
        value.allocateHolder = allocateHolder;
        value.releaseHolder = releaseHolder;
        value.initializePlan = CreateOwnedMidsizeBackendZeroPlan;
        value.releasePlan = DestroyOwnedMidsizeBackendZeroPlan;
        // QueryAnalysisPlanWorkspace returns zero for every supported plan.
        return value;
    }();
    return bindings;
}

const AnalysisNumericalBindings&
UnscaledMidsizeAnalysisNumericalBindings() noexcept
{
    static const AnalysisNumericalBindings bindings = [] {
        AnalysisNumericalBindings value{};
        value.auxiliarySelector = &kGenericAuxiliarySelector;
        value.complex.forwardDispatch = runForward;
        return value;
    }();
    return bindings;
}

AnalysisNumericalBindings MakeUnscaledMidsizeAnalysisNumericalBindings(
    const std::int32_t* const auxiliarySelector) noexcept
{
    AnalysisNumericalBindings value = UnscaledMidsizeAnalysisNumericalBindings();
    if (auxiliarySelector != nullptr)
        value.auxiliarySelector = auxiliarySelector;
    value.alternateDualPre = FoldDualPrePacked;
    value.alternateSinglePre = FoldSinglePrePacked;
    value.alternateMid = MixMidPacked;
    value.alternatePost = MixPostPacked;
    BindNativeCompleteAnalysisForward(value);
    return value;
}

}  // namespace catb::aac::recovered
