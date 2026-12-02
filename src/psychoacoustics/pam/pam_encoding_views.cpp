#include "pam_encoding_views.h"

#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8, "the recovered owner tables use 64-bit pointers");

void storePointer(void* const owner, const std::size_t tableOffset,
                  const std::size_t channelIndex, const void* const value) noexcept
{
    const std::size_t slotOffset = tableOffset + channelIndex * sizeof(void*);
    std::memcpy(static_cast<std::uint8_t*>(owner) + slotOffset, &value,
                sizeof(value));
}

}  // namespace

void* PamEncodingViewFromChannelState(void* const gChannelState) noexcept
{
    return static_cast<std::uint8_t*>(gChannelState) + kPamEncodingViewOffset;
}

const void* PamEncodingViewFromChannelState(
    const void* const gChannelState) noexcept
{
    return static_cast<const std::uint8_t*>(gChannelState) +
           kPamEncodingViewOffset;
}

void BindPamChannelViews(void* const owner, const std::size_t channelIndex,
                         void* const tBuffer,
                         void* const gChannelState) noexcept
{
    void* const encodingView = PamEncodingViewFromChannelState(gChannelState);
    storePointer(owner, kPamTTableOffset, channelIndex, tBuffer);
    storePointer(owner, kPamGTableOffset, channelIndex, gChannelState);
    storePointer(owner, kPamETableOffset, channelIndex, encodingView);
}

}  // namespace catb::aac::recovered
