#include "transform_plan.h"

#include <cstring>
#include <type_traits>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(sizeof(std::uint32_t) == 4);
static_assert(std::is_standard_layout<ComplexTransformPlan>::value);
static_assert(offsetof(ComplexTransformPlan, exponent) == 0x04);
static_assert(offsetof(ComplexTransformPlan, scaleEnabled) == 0x08);
static_assert(offsetof(ComplexTransformPlan, scaleBits) == 0x10);
static_assert(offsetof(ComplexTransformPlan, workspaceBytes) == 0x18);
static_assert(offsetof(ComplexTransformPlan, permutationTable) == 0x30);
static_assert(offsetof(ComplexTransformPlan, stageCoefficients) == 0x38);
static_assert(sizeof(ComplexTransformPlan) == 0x40);

float LoadFloatBits(std::uint32_t bits)
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

}  // namespace

std::int32_t RunBackendVariantZeroPlan(
    void* firstInput,
    void* secondInput,
    void* firstOutput,
    void* secondOutput,
    ComplexTransformPlan* plan,
    void* workspace,
    const BackendVariantZeroBindings& bindings)
{
    if (plan == nullptr)
        return -8;
    if (plan->kind != 5)
        return -17;
    if (firstInput == nullptr || secondInput == nullptr ||
        firstOutput == nullptr || secondOutput == nullptr)
        return -8;

    const std::int32_t exponent = plan->exponent;
    if (exponent < 6) {
        if (plan->scaleEnabled == 0) {
            bindings.smallUnscaled[exponent](
                firstInput, secondInput, firstOutput, secondOutput);
        } else {
            bindings.smallScaled[exponent](
                firstInput, secondInput, firstOutput, secondOutput, plan->scaleBits);
        }
        return 0;
    }

    void* alignedWorkspace = nullptr;
    void* allocatedWorkspace = nullptr;
    const bool suppliedWorkspace = workspace != nullptr;
    if (plan->workspaceBytes > 0) {
        if (suppliedWorkspace) {
            const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(workspace);
            const std::uintptr_t aligned = (address + 0x3fu) & ~std::uintptr_t(0x3f);
            alignedWorkspace = reinterpret_cast<void*>(aligned);
        } else {
            allocatedWorkspace = bindings.allocateWorkspace(plan->workspaceBytes);
            if (allocatedWorkspace == nullptr)
                return -9;
            alignedWorkspace = allocatedWorkspace;
        }
    }

    const std::uint32_t shift = static_cast<std::uint32_t>(exponent) & 31u;
    const std::uint32_t transformLength = 1u << shift;
    if (exponent > 10) {
        bindings.largeTransform(
            plan, firstInput, secondInput, firstOutput, secondOutput,
            exponent, alignedWorkspace);
    } else {
        if (firstInput == firstOutput) {
            bindings.permuteInPlace(
                firstOutput, transformLength, plan->permutationTable);
        } else {
            bindings.permuteCopy(
                firstInput, firstOutput, transformLength, plan->permutationTable);
        }

        if (secondInput == secondOutput) {
            bindings.permuteInPlace(
                secondOutput, transformLength, plan->permutationTable);
        } else {
            bindings.permuteCopy(
                secondInput, secondOutput, transformLength, plan->permutationTable);
        }

        bindings.butterflyStage(
            static_cast<float*>(firstOutput), static_cast<float*>(secondOutput),
            static_cast<std::int32_t>(transformLength), plan->stageCoefficients);

        if (plan->scaleEnabled != 0) {
            bindings.scaleBuffer(
                LoadFloatBits(plan->scaleBits),
                static_cast<float*>(firstOutput), transformLength);
            bindings.scaleBuffer(
                LoadFloatBits(plan->scaleBits),
                static_cast<float*>(secondOutput), transformLength);
        }
    }

    if (allocatedWorkspace != nullptr)
        bindings.releaseWorkspace(allocatedWorkspace);
    return 0;
}

}  // namespace catb::aac::recovered
