#include "psychoacoustic_kernels.h"

#include <cstring>

namespace catb::aac::recovered {
namespace {

float floatFromBits(std::uint32_t bits)
{
    float value;
    static_assert(sizeof(value) == sizeof(bits));
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double doubleFromBits(std::uint64_t bits)
{
    double value;
    static_assert(sizeof(value) == sizeof(bits));
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

constexpr std::uint32_t kMantissaOffsetBits[] = {
    0x3c8ab419u, 0x3d4f3fd6u, 0x3dac0b09u, 0x3deff072u,
    0x3e19a917u, 0x3e3b191bu, 0x3e5c493eu, 0x3e7d3a71u,
    0x3e8ef6d1u, 0x3e9f31dcu, 0x3eaf4eccu, 0x3ebf4e0eu,
    0x3ecf300fu, 0x3edef53bu, 0x3eee9df8u, 0x3efe2aacu,
    0x3f06cddeu, 0x3f0e78c4u, 0x3f161638u, 0x3f1da66au,
    0x3f252986u, 0x3f2c9fbau, 0x3f340932u, 0x3f3b6619u,
    0x3f42b699u, 0x3f49faddu, 0x3f51330cu, 0x3f585f4eu,
    0x3f5f7fcbu, 0x3f6694a9u, 0x3f6d9e0eu, 0x3f749c1eu,
    0x3f7b8effu, 0x3f813b69u, 0x3f84a9deu, 0x3f8812f0u,
    0x3f8b76aeu, 0x3f8ed52au, 0x3f922e74u, 0x3f95829cu,
    0x3f98d1b2u, 0x3f9c1bc4u, 0x3f9f60e2u, 0x3fa2a11bu,
    0x3fa5dc7du, 0x3fa91317u, 0x3fac44f7u, 0x3faf722au,
    0x3fb29abeu, 0x3fb5bec1u, 0x3fb8de40u, 0x3fbbf947u,
    0x3fbf0fe3u, 0x3fc22222u, 0x3fc5300eu, 0x3fc839b4u,
    0x3fcb3f21u, 0x3fce405fu, 0x3fd13d7au, 0x3fd4367eu,
    0x3fd72b76u, 0x3fda1c6du, 0x3fdd096du, 0x3fdff281u,
    0x3fe2d7b3u, 0x3fe5b90fu, 0x3fe8969du, 0x3feb7068u,
    0x3fee467bu, 0x3ff118ddu, 0x3ff3e79au, 0x3ff6b2bau,
    0x3ff97a47u, 0x3ffc3e49u, 0x3ffefecau, 0x4000dde9u,
    0x40023ab6u, 0x400395cfu, 0x4004ef38u, 0x400646f7u,
    0x40079d0eu, 0x4008f182u, 0x400a4458u, 0x400b9592u,
    0x400ce535u, 0x400e3344u, 0x400f7fc4u, 0x4010cab8u,
    0x40121424u, 0x40135c0bu, 0x4014a271u, 0x4015e75au,
    0x40172ac8u, 0x40186cc0u, 0x4019ad45u, 0x401aec59u,
    0x401c2a01u, 0x401d6640u, 0x401ea118u, 0x401fda8du,
    0x402112a2u, 0x4022495bu, 0x40237eb9u, 0x4024b2c1u,
    0x4025e575u, 0x402716d7u, 0x402846ecu, 0x402975b6u,
    0x402aa337u, 0x402bcf72u, 0x402cfa6au, 0x402e2422u,
    0x402f4c9du, 0x403073ddu, 0x403199e4u, 0x4032beb6u,
    0x4033e254u, 0x403504c1u, 0x40362601u, 0x40374614u,
    0x403864ffu, 0x403982c2u, 0x403a9f61u, 0x403bbaddu,
    0x403cd539u, 0x403dee78u, 0x403f069bu, 0x40401da5u,
};
static_assert(sizeof(kMantissaOffsetBits) / sizeof(kMantissaOffsetBits[0]) == 128);

constexpr LaneBlockMetricTableBindings kLaneBlockMetricTables{
    0x3F800000u,
    0x7E967699u,
    0x3E2A152Du,
};

constexpr ApproximatePowerDbTableBindings kTables{
    kMantissaOffsetBits,
    0x4040A8C1u,
};

}  // namespace

ClampedBandProductBindings NativeClampedBandProductBindings(
    PsychoacousticErrorFactory errorFactory) noexcept
{
    return {
        floatFromBits(0x00800000u),
        doubleFromBits(0x3FF0000000000000ULL),
        doubleFromBits(0x41CDCD6500000000ULL),
        doubleFromBits(0x7C2485CE9E7A065FULL),
        floatFromBits(0x3E2A152Du),
        errorFactory,
    };
}

void* AccumulateClampedBandProduct(
    const float* bandValues,
    const float* bandThreshold,
    int bandWidth,
    float* outMeasure,
    PsychoacousticErrorFactory errorFactory)
{
    const auto bindings = NativeClampedBandProductBindings(errorFactory);
    return AccumulateClampedBandProduct(
        bandValues, bandThreshold, bandWidth, outMeasure, bindings);
}

void* DispatchPamBandProduct(
    const float* bandValues, const float* bandThreshold, int bandWidth,
    float* outMeasure, PsychoacousticErrorFactory errorFactory,
    std::int32_t cpuSelector)
{
    if (cpuSelector > 0) {
        (void)AccumulateLimitedEnergyScore(
            bandValues, bandThreshold, bandWidth, outMeasure);
        return nullptr;
    }
    return AccumulateClampedBandProduct(
        bandValues, bandThreshold, bandWidth, outMeasure, errorFactory);
}

LimitedEnergyScoreBindings NativeLimitedEnergyScoreBindings() noexcept
{
    return {
        kLaneBlockMetricTables,
        floatFromBits(0x7F800000u),
        floatFromBits(0x3E2A152Du),
        doubleFromBits(0x41CDCD6500000000ULL),
        doubleFromBits(0x7C2485CE9E7A065FULL),
        doubleFromBits(0x3FF0000000000000ULL),
    };
}

int AccumulateLimitedEnergyScore(
    const float* samples,
    const float* scaleDivisor,
    int sampleCount,
    float* score)
{
    const auto bindings = NativeLimitedEnergyScoreBindings();
    return AccumulateLimitedEnergyScore(
        samples, scaleDivisor, sampleCount, score, bindings);
}

const LaneBlockMetricTableBindings& NativeLaneBlockMetricTables() noexcept
{
    return kLaneBlockMetricTables;
}

SfbWindowKernelBindings NativeSfbWindowKernelBindings(
    double (*scalarTransform)(double)) noexcept
{
    return {
        0x3F000000u,
        0x40C90FDBu,
        0x3F800000u,
        0x3ED70A3Du,
        0x3DA3D70Au,
        scalarTransform,
    };
}

const ApproximatePowerDbTableBindings& NativeApproximatePowerDbTables() noexcept
{
    return kTables;
}

float ApproximatePowerDb(const float* value)
{
    return ApproximatePowerDb(value, NativeApproximatePowerDbTables());
}

}  // namespace catb::aac::recovered
