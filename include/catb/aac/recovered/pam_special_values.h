#ifndef CATB_AAC_RECOVERED_PAM_SPECIAL_VALUES_H
#define CATB_AAC_RECOVERED_PAM_SPECIAL_VALUES_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamSpecialPresenceOffset = 0x5B8;
inline constexpr std::size_t kPamSpecialValuesOffset = 0x5BC;
inline constexpr std::size_t kPamSpecialCompanionValuesOffset = 0x79C;
inline constexpr std::size_t kPamSpecialSourceValuePlaneOffset = 0x78;

// Mirrors the PAM preparation copy from an optional element-payload record.
// specialPayloadRecord points at payload + 0x19EC: its byte plane starts at
// +0 and its signed DWORD plane at +0x78. Null clears E+0x5B8 but leaves both
// tables unchanged; non-null sets that byte to one. Modes 0/1/3 copy 2x26
// entries, mode 2 copies 3x40, and other modes leave the tables unchanged.
// E+0x79C receives the byte plane zero-extended to DWORDs.
void CopyPamSpecialTablesFromPayloadRecord(std::int32_t mode,
                                           const void* specialPayloadRecord,
                                           void* encodingView) noexcept;

}  // namespace catb::aac::recovered

#endif
