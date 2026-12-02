#include "backend_zero_plan.h"

#include "analysis_tables.h"
#include "backend_zero_tables.h"
#include "transform_plan.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kPlanAlignment = 64;
constexpr std::size_t kPlanPrefixBytes = 0x90;

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(offsetof(ComplexTransformPlan, permutationTable) == 0x30);
static_assert(offsetof(ComplexTransformPlan, stageCoefficients) == 0x38);
static_assert(sizeof(ComplexTransformPlan) == 0x40);

std::size_t ownedStorageBytes(std::uint32_t exponent)
{
    const std::size_t length = std::size_t{1} << exponent;
    const std::size_t permutationBytes =
        (length * 8u + 0x47u) & ~std::size_t{0x3f};
    const std::size_t stageBytes =
        (length + 0x43u) & ~std::size_t{0x3f};
    return permutationBytes + stageBytes + 0x100u;
}

void storeAllocationBase(void* plan, void* allocationBase)
{
    std::memcpy(static_cast<unsigned char*>(plan) + 0x28,
                &allocationBase, sizeof(allocationBase));
}

void* loadAllocationBase(const void* plan)
{
    void* allocationBase;
    std::memcpy(&allocationBase,
                static_cast<const unsigned char*>(plan) + 0x28,
                sizeof(allocationBase));
    return allocationBase;
}

}  // namespace

std::int32_t CreateOwnedMidsizeBackendZeroPlan(
    void** outPlan,
    std::uint32_t exponent,
    std::int32_t option,
    std::int32_t hint)
{
    if (outPlan == nullptr)
        return -8;

    if (exponent < 6u || exponent > 10u)
        return -15;
    if (option != 8)
        return -16;

    const std::size_t allocationBytes = ownedStorageBytes(exponent);
    void* const allocationBase = ::operator new(
        allocationBytes, std::align_val_t{kPlanAlignment}, std::nothrow);
    if (allocationBase == nullptr)
        return -9;

    std::memset(allocationBase, 0, kPlanPrefixBytes);
    auto* const plan = ::new (allocationBase) ComplexTransformPlan;
    plan->exponent = static_cast<std::int32_t>(exponent);
    plan->reserved_14 = static_cast<std::uint32_t>(hint);
    plan->reserved_1c[0] = 0;

    plan->kind = 4;
    plan->scaleEnabled = 0;
    plan->reserved_0c = 0;

    void* const permutationStorage =
        static_cast<unsigned char*>(allocationBase) + kPlanPrefixBytes;
    plan->permutationTable = ::new (permutationStorage)
        std::int32_t[(std::size_t{1} << (exponent - 2)) + 1];
    void* const coefficientStorage = BuildBackendZeroPermutationTable(
        static_cast<std::int32_t>(exponent), plan->permutationTable);
    const auto coefficientOffset = static_cast<unsigned char*>(coefficientStorage) -
        static_cast<unsigned char*>(allocationBase);
    plan->stageCoefficients = ::new (coefficientStorage)
        float[(allocationBytes - static_cast<std::size_t>(coefficientOffset)) / sizeof(float)];
    (void)BuildBackendZeroStageTable(
        static_cast<std::uint8_t>(exponent), NativeBackendZeroStageSeed(),
        10, plan->stageCoefficients);

    plan->workspaceBytes = 0;
    plan->reserved_1c[0] = 1;
    storeAllocationBase(plan, allocationBase);
    plan->kind = 5;
    *outPlan = plan;
    return 0;
}

void DestroyOwnedMidsizeBackendZeroPlan(void* planStorage)
{
    if (planStorage == nullptr)
        return;

    auto* const plan = static_cast<ComplexTransformPlan*>(planStorage);
    if (plan->kind != 5)
        return;

    plan->kind = 0;
    if (plan->reserved_1c[0] == 1) {
        void* const allocationBase = loadAllocationBase(plan);
        if (allocationBase != nullptr) {
            ::operator delete(allocationBase, std::align_val_t{kPlanAlignment});
        }
    }
}

}  // namespace catb::aac::recovered
