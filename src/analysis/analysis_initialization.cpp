#include "analysis_initialization.h"
#include "analysis_tables.h"

#include <cstddef>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(sizeof(AnalysisPlanHolder) == 0x10);
static_assert(offsetof(AnalysisPlanHolder, workspace) == 8);

constexpr std::uint32_t kSizeError = 0x73697A65u;

template <class T>
T load(const void* object, std::size_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(object) + offset,
                sizeof(value));
    return value;
}

template <class T>
void store(void* object, std::size_t offset, const T& value)
{
    std::memcpy(static_cast<unsigned char*>(object) + offset, &value,
                sizeof(value));
}

std::int32_t signedBits(std::uint32_t value)
{
    return value <= 0x7FFFFFFFu ? static_cast<std::int32_t>(value)
                               : -1 - static_cast<std::int32_t>(~value);
}

}  // namespace

std::int32_t QueryAnalysisPlanWorkspace(
    const void* plan, std::int32_t* workspaceBytes)
{
    if (workspaceBytes == nullptr || plan == nullptr)
        return -8;
    if (load<std::int32_t>(plan, 0) != 5)
        return -17;
    const std::int32_t size = load<std::int32_t>(plan, 0x18);
    if (size < 1)
        *workspaceBytes = 0;
    else
        *workspaceBytes = signedBits(static_cast<std::uint32_t>(size) + 0x40u);
    return 0;
}

AnalysisPlanHolder* CreateAnalysisPlanHolder(
    std::uint32_t exponent, std::uint32_t family,
    const AnalysisInitializationBindings& bindings)
{
    if (family != 0)
        return nullptr;

    auto* const holder = static_cast<AnalysisPlanHolder*>(
        bindings.allocateHolder(sizeof(AnalysisPlanHolder)));
    if (holder == nullptr)
        return nullptr;
    holder->plan = nullptr;
    holder->workspace = nullptr;

    std::int32_t workspaceBytes = 0;
    const std::int32_t initialized = bindings.initializePlan(
        &holder->plan, exponent, 8, 1);
    if (initialized != 0 ||
        QueryAnalysisPlanWorkspace(holder->plan, &workspaceBytes) != 0) {
        DestroyAnalysisPlanHolder(holder, bindings);
        return nullptr;
    }
    if (workspaceBytes != 0)
        holder->workspace = bindings.allocateWorkspace(workspaceBytes);
    return holder;
}

void DestroyAnalysisPlanHolder(
    AnalysisPlanHolder* holder, const AnalysisInitializationBindings& bindings)
{
    if (holder == nullptr)
        return;
    if (holder->plan != nullptr)
        bindings.releasePlan(holder->plan);
    if (holder->workspace != nullptr)
        bindings.releaseWorkspace(holder->workspace);
    bindings.releaseHolder(holder, sizeof(AnalysisPlanHolder));
}

std::uint32_t InitializeAnalysisComplexState(
    void* state, std::uint32_t complexLength,
    const AnalysisInitializationBindings& bindings)
{
    if (load<std::uint32_t>(state, 0x0C) == complexLength)
        return 0;
    if (load<std::uint32_t>(state, 0x0C) != 0 &&
        load<AnalysisPlanHolder*>(state, 0x10) != nullptr) {
        DestroyAnalysisPlanHolder(load<AnalysisPlanHolder*>(state, 0x10), bindings);
    }

    const std::uint32_t preceding = complexLength - 1u;
    store(state, 0x0C, complexLength);
    if ((complexLength & preceding) != 0)
        return kSizeError;

    std::uint32_t exponent = 0;
    for (std::uint32_t remaining = preceding; remaining != 0; remaining >>= 1)
        ++exponent;
    store(state, 8, exponent);
    AnalysisPlanHolder* const holder = CreateAnalysisPlanHolder(
        exponent & 0x00FFFFFFu, exponent >> 24, bindings);
    store(state, 0x10, holder);
    return holder != nullptr ? 0 : kSizeError;
}

std::uint64_t InitializeAnalysisTransformDescriptor(
    AnalysisTransformDescriptor* descriptor, std::uint32_t sampleCount,
    const AnalysisInitializationBindings& bindings)
{
    if (sampleCount < 0x20)
        return kSizeError;

    const float normalization = bindings.normalizationNumerator /
                                static_cast<float>(sampleCount);
    if (load<std::uint32_t>(descriptor, 0) != sampleCount) {
        const float* const coefficients = NativeAnalysisTransformCoefficients(sampleCount);
        store(descriptor, 0x20, coefficients);
        if (coefficients == nullptr)
            return kSizeError;
        void* const state = reinterpret_cast<unsigned char*>(descriptor) + 8;
        if (InitializeAnalysisComplexState(state, sampleCount >> 1, bindings) != 0)
            return kSizeError;
        store(descriptor, 0, sampleCount);
    }

    if (normalization != 0.0f) {
        store(descriptor, 0x28, normalization);
    } else {
        const float argument = bindings.zeroNormalizationNumerator /
                               static_cast<float>(sampleCount);
        const float finished = bindings.finishZeroNormalization(argument);
        store(descriptor, 0x28, finished);
    }
    return 0;
}

}  // namespace catb::aac::recovered
