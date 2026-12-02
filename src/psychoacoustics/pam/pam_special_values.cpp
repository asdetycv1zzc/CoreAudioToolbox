#include "pam_special_values.h"

#include <cstring>

namespace catb::aac::recovered {
namespace {

struct SpecialTableShape {
    std::size_t rows;
    std::size_t columns;
};

SpecialTableShape shapeForMode(const std::int32_t mode) noexcept
{
    if (mode == 2) {
        return {3, 40};
    }
    if (mode == 0 || mode == 1 || mode == 3) {
        return {2, 26};
    }
    return {0, 0};
}

}  // namespace

void CopyPamSpecialTablesFromPayloadRecord(
    const std::int32_t mode, const void* const specialPayloadRecord,
    void* const encodingView) noexcept
{
    auto* const encoding = static_cast<std::uint8_t*>(encodingView);
    encoding[kPamSpecialPresenceOffset] = specialPayloadRecord == nullptr ? 0 : 1;
    if (specialPayloadRecord == nullptr) {
        return;
    }

    const SpecialTableShape shape = shapeForMode(mode);
    const std::size_t count = shape.rows * shape.columns;
    if (count == 0) {
        return;
    }

    const auto* const source = static_cast<const std::uint8_t*>(specialPayloadRecord);
    const auto* const sourceValues = source + kPamSpecialSourceValuePlaneOffset;
    auto* const destinationValues = encoding + kPamSpecialValuesOffset;
    auto* const destinationCompanion = encoding + kPamSpecialCompanionValuesOffset;

    for (std::size_t index = 0; index < count; ++index) {
        std::int32_t value;
        std::memcpy(&value, sourceValues + index * sizeof(value), sizeof(value));
        std::memcpy(destinationValues + index * sizeof(value), &value, sizeof(value));

        const std::uint32_t companionValue = source[index];
        std::memcpy(destinationCompanion + index * sizeof(companionValue),
                    &companionValue, sizeof(companionValue));
    }
}

}  // namespace catb::aac::recovered
