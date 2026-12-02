#include "analysis_transform.h"

#include <cstddef>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(FloatPair) == 16);
static_assert(offsetof(FloatPair, first) == 0);
static_assert(offsetof(FloatPair, second) == 8);

template <class T>
T load(const void* object, std::size_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(object) + offset,
                sizeof(value));
    return value;
}

void* embeddedComplexState(AnalysisTransformDescriptor* descriptor)
{
    return reinterpret_cast<unsigned char*>(descriptor) + 8;
}

int selectAuxiliary(const AnalysisNumericalBindings& bindings)
{
    const int value = *bindings.auxiliarySelector;
    return value == -1 ? bindings.initializeAuxiliarySelector() : value;
}

}  // namespace

std::uint32_t RunAnalysisComplexStage(
    void* const state, const FloatPair* const inputs,
    const FloatPair* const outputs, const int direction,
    const AnalysisComplexStageBindings& bindings)
{
    const void* const holder = load<void*>(state, 0x10);
    if (holder == nullptr)
        return load<std::uint32_t>(holder, 0);

    if (load<std::uint32_t>(state, 8) < 0x01000000u) {
        void* const plan = load<void*>(holder, 0);
        if (plan != nullptr) {
            if (direction == 1) {
                bindings.forwardDispatch(inputs->first, inputs->second,
                    outputs->first, outputs->second, plan, load<void*>(holder, 8));
            } else if (direction == -1) {
                bindings.inverseDispatch(inputs->first, inputs->second,
                    outputs->first, outputs->second, plan, load<void*>(holder, 8));
            }
        }
    }
    return 0;
}

std::uint64_t RunDualBufferAnalysisTransform(
    AnalysisTransformDescriptor* const descriptor, float* const first,
    float* const second, const AnalysisNumericalBindings& bindings)
{
    const float* coefficients = load<const float*>(descriptor, 0x20);
    if (coefficients == nullptr)
        return 0x21737474u;

    alignas(16) float scratch[2048];
    std::uint32_t preCount = load<std::uint32_t>(descriptor, 0);
    const std::uint32_t half = preCount >> 1;
    alignas(16) FloatPair firstScratch = {scratch, scratch + half};
    alignas(16) FloatPair secondScratch = {
        scratch + preCount, scratch + ((preCount * 3u) >> 1),
    };
    alignas(16) FloatPair outputs = {second, second + half};

    int implementation = *bindings.auxiliarySelector;
    if (implementation == -1) {
        implementation = bindings.initializeAuxiliarySelector();
        preCount = load<std::uint32_t>(descriptor, 0);
        coefficients = load<const float*>(descriptor, 0x20);
    }
    if (implementation < 1) {
        FoldDualPre(first, second, coefficients, &firstScratch, &secondScratch,
                    bindings.preScale, preCount, bindings.signXorMask);
    } else {
        bindings.alternateDualPre(first, second, coefficients,
            &firstScratch, &secondScratch, bindings.preScale, preCount,
            bindings.signXorMask);
    }
    (void)RunAnalysisComplexStage(embeddedComplexState(descriptor),
                                  &firstScratch, &outputs, 1, bindings.complex);

    implementation = selectAuxiliary(bindings);
    coefficients = load<const float*>(descriptor, 0x20);
    const std::uint32_t midCount = load<std::uint32_t>(descriptor, 0);
    if (implementation < 1)
        MixMid(&outputs, coefficients, first, midCount);
    else
        bindings.alternateMid(&outputs, coefficients, first, midCount);

    outputs = firstScratch;
    (void)RunAnalysisComplexStage(embeddedComplexState(descriptor),
                                  &secondScratch, &outputs, 1, bindings.complex);

    implementation = selectAuxiliary(bindings);
    coefficients = load<const float*>(descriptor, 0x20);
    const std::uint32_t postCount = load<std::uint32_t>(descriptor, 0);
    if (implementation < 1)
        MixPost(&outputs, coefficients, second, postCount, bindings.signXorMask);
    else
        bindings.alternatePost(&outputs, coefficients, second, postCount,
                                bindings.signXorMask);
    return 0;
}

std::uint64_t RunSingleBufferAnalysisTransform(
    AnalysisTransformDescriptor* const descriptor, float* const first,
    float* const second, const AnalysisNumericalBindings& bindings)
{
    const float* coefficients = load<const float*>(descriptor, 0x20);
    if (coefficients == nullptr)
        return 0x21737474u;

    alignas(16) float scratch[1024];
    const std::uint32_t initialCount = load<std::uint32_t>(descriptor, 0);
    const std::uint32_t half = initialCount >> 1;
    alignas(16) FloatPair firstScratch = {scratch, scratch + half};
    alignas(16) FloatPair outputs = {second, second + half};

    int implementation = *bindings.auxiliarySelector;
    if (implementation == -1) {
        implementation = bindings.initializeAuxiliarySelector();
        coefficients = load<const float*>(descriptor, 0x20);
    }
    const std::uint32_t preCount = load<std::uint32_t>(descriptor, 0);
    if (implementation < 1) {
        FoldSinglePre(first, second, coefficients, &firstScratch,
                      bindings.preScale, preCount, bindings.signXorMask);
    } else {
        bindings.alternateSinglePre(first, second, coefficients, &firstScratch,
            bindings.preScale, preCount, bindings.signXorMask);
    }
    (void)RunAnalysisComplexStage(embeddedComplexState(descriptor),
                                  &firstScratch, &outputs, 1, bindings.complex);

    implementation = selectAuxiliary(bindings);
    coefficients = load<const float*>(descriptor, 0x20);
    const std::uint32_t midCount = load<std::uint32_t>(descriptor, 0);
    if (implementation < 1)
        MixMid(&outputs, coefficients, first, midCount);
    else
        bindings.alternateMid(&outputs, coefficients, first, midCount);
    return 0;
}

}  // namespace catb::aac::recovered
