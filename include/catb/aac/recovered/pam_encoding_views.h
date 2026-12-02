#ifndef CATB_AAC_RECOVERED_PAM_ENCODING_VIEWS_H
#define CATB_AAC_RECOVERED_PAM_ENCODING_VIEWS_H

#include <cstddef>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamTTableOffset = 0x000;
inline constexpr std::size_t kPamGTableOffset = 0x178;
inline constexpr std::size_t kPamETableOffset = 0x2F0;
inline constexpr std::size_t kPamEncodingViewOffset = 0x6088;

// The native constructor allocates T buffers separately from each G channel
// object. On success it binds T_i, G_i, and the embedded G_i + 0x6088 view into
// the owner's +0, +0x178, and +0x2F0 tables, respectively.
// The caller supplies a valid owner, non-null 0x1000-byte T allocation, and
// non-null 0xC620-byte G allocation; channelIndex must be within the configured
// channel count (at most eight). Allocation and failure handling are separate.
void BindPamChannelViews(void* owner, std::size_t channelIndex,
                         void* tBuffer, void* gChannelState) noexcept;

// Resolves the embedded encoding-record view used by the owner's E table.
// gChannelState must point to the native 0xC620-byte channel allocation.
void* PamEncodingViewFromChannelState(void* gChannelState) noexcept;
const void* PamEncodingViewFromChannelState(const void* gChannelState) noexcept;

}  // namespace catb::aac::recovered

#endif
