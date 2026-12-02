#include "analysis_state.h"

#include "analysis_initialization.h"
#include "analysis_primitives.h"
#include "analysis_tables.h"
#include "backend_zero_runtime.h"
#include "backend_intermediate_runtime.h"

#include <cstddef>
#include <cstdint>
#include <new>

namespace catb::aac::recovered {

struct OwnedAnalysisState {
    AnalysisWindowState window{};
    AnalysisPlanHolder* fullHolder = nullptr;
    AnalysisPlanHolder* segmentHolder = nullptr;
    float* historyStorage = nullptr;
    std::uint8_t* previousShapeStorage = nullptr;
    std::uint32_t channelCount = 0;
    std::uint64_t historyElements = 0;
};

namespace {

constexpr std::uint32_t kFullSampleCount = 1024;
constexpr std::uint32_t kSegmentSampleCount = 128;
constexpr std::uint32_t kMinimumChannels = 1;
constexpr std::uint32_t kMaximumChannels = 8;
constexpr std::size_t kBufferAlignment = 16;
constexpr std::int32_t kNullOutputError = -8;
constexpr std::int32_t kInvalidChannelCountError = -6;
constexpr std::int32_t kAllocationError = -9;
constexpr std::int32_t kMissingWindowTableError = -2;
constexpr std::int32_t kTransformInitializationError = 0x73697A65;

template <class T>
T* allocateAlignedArray(std::size_t bytes) noexcept
{
    void* const storage = ::operator new(bytes, std::align_val_t{kBufferAlignment},
                                         std::nothrow);
    return storage == nullptr ? nullptr : ::new (storage) T[bytes / sizeof(T)];
}

void releaseAlignedBytes(void* memory) noexcept
{
    if (memory != nullptr)
        ::operator delete(memory, std::align_val_t{kBufferAlignment});
}

void releaseHolder(AnalysisPlanHolder*& holder) noexcept
{
    if (holder != nullptr) {
        DestroyAnalysisPlanHolder(
            holder, NativeCompleteAnalysisInitializationBindings());
        holder = nullptr;
    }
}

}  // namespace

std::int32_t CreateOwnedAnalysisState(
    OwnedAnalysisState** outState, std::uint32_t channelCount)
{
    if (outState == nullptr)
        return kNullOutputError;

    if (channelCount < kMinimumChannels || channelCount > kMaximumChannels)
        return kInvalidChannelCountError;

    auto* const state = new (std::nothrow) OwnedAnalysisState{};
    if (state == nullptr)
        return kAllocationError;

    const AnalysisInitializationBindings& initialization =
        NativeCompleteAnalysisInitializationBindings();
    std::uint64_t status = InitializeAnalysisTransformDescriptor(
        &state->window.fullTransform, kFullSampleCount, initialization);
    state->fullHolder = state->window.fullTransform.complexState.holder;
    if (status != 0) {
        DestroyOwnedAnalysisState(state);
        return kTransformInitializationError;
    }

    state->channelCount = channelCount;
    state->historyElements =
        static_cast<std::uint64_t>(kFullSampleCount) * channelCount;
    const std::size_t historyBytes = static_cast<std::size_t>(
        state->historyElements * sizeof(float));
    state->historyStorage = allocateAlignedArray<float>(historyBytes);
    if (state->historyStorage == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kAllocationError;
    }
    state->window.history = state->historyStorage;
    state->window.historyElements = state->historyElements;

    state->previousShapeStorage = allocateAlignedArray<std::uint8_t>(channelCount);
    if (state->previousShapeStorage == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kAllocationError;
    }
    state->window.previousShape = state->previousShapeStorage;
    state->window.channelCount = channelCount;

    ResetOwnedAnalysisState(state);

    status = InitializeAnalysisTransformDescriptor(
        &state->window.segmentTransform, kSegmentSampleCount, initialization);
    state->segmentHolder = state->window.segmentTransform.complexState.holder;
    if (status != 0) {
        DestroyOwnedAnalysisState(state);
        return kTransformInitializationError;
    }

    const float* const shape0Full =
        NativeAnalysisWindowCoefficients(0, kFullSampleCount);
    if (shape0Full == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kMissingWindowTableError;
    }
    state->window.shapes[0].full = const_cast<float*>(shape0Full);

    const float* const shape0Segment =
        NativeAnalysisWindowCoefficients(0, kSegmentSampleCount);
    if (shape0Segment == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kMissingWindowTableError;
    }
    state->window.shapes[0].segment = const_cast<float*>(shape0Segment);

    const float* const shape1Full =
        NativeAnalysisWindowCoefficients(1, kFullSampleCount);
    if (shape1Full == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kMissingWindowTableError;
    }
    state->window.shapes[1].full = const_cast<float*>(shape1Full);

    const float* const shape1Segment =
        NativeAnalysisWindowCoefficients(1, kSegmentSampleCount);
    if (shape1Segment == nullptr) {
        DestroyOwnedAnalysisState(state);
        return kMissingWindowTableError;
    }
    state->window.shapes[1].segment = const_cast<float*>(shape1Segment);

    *outState = state;
    return 0;
}

AnalysisWindowState* GetOwnedAnalysisWindowState(
    OwnedAnalysisState* state) noexcept
{
    return state != nullptr ? &state->window : nullptr;
}

const AnalysisWindowBindings& OwnedAnalysisWindowBindings() noexcept
{
    return NativeAnalysisWindowBindings();
}

void ResetOwnedAnalysisState(OwnedAnalysisState* state) noexcept
{
    if (state == nullptr)
        return;

    if (state->channelCount != 0) {
        for (std::uint32_t channel = 0; channel < state->channelCount; ++channel)
            state->previousShapeStorage[channel] = 0;
    }

    if (state->historyElements != 0) {
        for (std::uint64_t sample = 0; sample < state->historyElements; ++sample)
            state->historyStorage[sample] = 0.0f;
    }
}

void DestroyOwnedAnalysisState(OwnedAnalysisState* state) noexcept
{
    if (state == nullptr)
        return;

    releaseHolder(state->segmentHolder);
    state->window.segmentTransform.complexState.holder = nullptr;
    releaseHolder(state->fullHolder);
    state->window.fullTransform.complexState.holder = nullptr;

    releaseAlignedBytes(state->previousShapeStorage);
    state->previousShapeStorage = nullptr;
    state->window.previousShape = nullptr;
    releaseAlignedBytes(state->historyStorage);
    state->historyStorage = nullptr;
    state->window.history = nullptr;

    delete state;
}

}  // namespace catb::aac::recovered
