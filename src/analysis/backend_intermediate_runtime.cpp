#include "backend_intermediate_runtime.h"

#include "analysis_tables.h"
#include "backend_zero_plan.h"
#include "backend_six_runtime.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

struct ComplexValue { float real, imaginary; };
struct Stage { std::uint32_t length, radix, lanes; };
constexpr std::size_t kAlignment = 64;
constexpr std::size_t kPrefixBytes = 0x90;

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t reverseBits(std::uint32_t value, std::uint32_t bits) noexcept
{
    std::uint32_t result = 0;
    for (std::uint32_t bit = 0; bit < bits; ++bit) {
        result = (result << 1) | (value & 1u);
        value >>= 1;
    }
    return result;
}

void* aligned64(void* address) noexcept
{
    const auto value = reinterpret_cast<std::uintptr_t>(address);
    return reinterpret_cast<void*>((value + 63u) & ~std::uintptr_t{63});
}

void* allocateWorkspace(std::int32_t bytes)
{
    return ::operator new(static_cast<std::size_t>(bytes),
                          std::align_val_t{kAlignment}, std::nothrow);
}

void releaseWorkspace(void* workspace)
{
    if (workspace != nullptr)
        ::operator delete(workspace, std::align_val_t{kAlignment});
}

// Reached C branches of StageTableSelector1_1B0FF0,
// StageTableSelector234_1BE640 / StageTableSelector3_1B7BE0,
// and StageTableSelector5_1C88D0. The arrays retain the native stage order.
std::size_t stagesFor(std::int32_t backend, std::uint32_t exponent,
                      Stage* stages) noexcept
{
    stages[0] = {16, 4, 4};
    if (exponent == 6) {
        stages[1] = {64, 4, 4};
        return 2;
    }
    if (backend == 1 || backend == 5) {
        const std::uint32_t lanes = backend == 5 ? 8u : 4u;
        stages[1] = {128, 8, lanes};
        stages[2] = {512, 4, lanes};
    } else {
        stages[1] = {64, 4, 4};
        stages[2] = {512, 8, 4};
    }
    return 3;
}

// Native builders fold the positive quarter-sine seed with SUBSS/VSUBSS
// from +0, not a sign-bit xor. In particular, their sine at index 0 is +0.
// No runtime trigonometry, extended-precision values or regenerated constants.
ComplexValue coefficient(std::uint32_t length, std::uint32_t index) noexcept
{
    const float* const seed = NativeBackendZeroStageSeed(); // DAT_1807FA6A0
    const std::uint32_t quarter = length / 4;
    const std::uint32_t stride = 1024u / length;
    if (index <= quarter)
        return {seed[(quarter - index) * stride], 0.0f - seed[index * stride]};
    if (index <= quarter * 2)
        return {0.0f - seed[(index - quarter) * stride],
                0.0f - seed[(quarter * 2 - index) * stride]};
    if (index <= quarter * 3)
        return {0.0f - seed[(quarter * 3 - index) * stride],
                seed[(index - quarter * 2) * stride]};
    return {seed[(index - quarter * 3) * stride],
            seed[(quarter * 4 - index) * stride]};
}

float* buildStage(float* output, const Stage& stage) noexcept
{
    const std::uint32_t subLength = stage.length / stage.radix;
    for (std::uint32_t j = 0; j < subLength; j += stage.lanes) {
        for (std::uint32_t branch = 1; branch < stage.radix; ++branch) {
            for (std::uint32_t lane = 0; lane < stage.lanes; ++lane) {
                const ComplexValue value = coefficient(stage.length, branch * (j + lane));
                output[lane] = value.real;
                output[stage.lanes + lane] = value.imaginary;
            }
            output += stage.lanes * 2;
        }
    }
    return output;
}

// First, untwiddled four-point pass in 0E72F0/207320/1056D0/12B3D0/14E8C0.
void firstFour(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float r02 = x[0].real + x[2].real;
    const float rd02 = x[0].real - x[2].real;
    const float b02 = x[0].imaginary + x[2].imaginary;
    const float bd02 = x[0].imaginary - x[2].imaginary;
    const float r13 = x[1].real + x[3].real;
    const float rd13 = x[1].real - x[3].real;
    const float b13 = x[1].imaginary + x[3].imaginary;
    const float bd13 = x[1].imaginary - x[3].imaginary;
    y[0] = {r02 + r13, b02 + b13};
    y[1] = {rd02 + bd13, bd02 - rd13};
    y[2] = {r02 - r13, b02 - b13};
    y[3] = {rd02 - bd13, bd02 + rd13};
}

// Selectors1..4 form (t3+t1), (t2+x0), then (odd+even).
// 14E8C0 forms (t1+t3) in the first16 pass, (t3+t1) later,
// and uses (x0+t2), then (even+odd), in both reached radix4 passes.
void stageFour(const ComplexValue* x, ComplexValue* y,
               bool selector5, bool firstStage) noexcept
{
    const bool ascendingOdd = selector5 && firstStage;
    const float oddReal = ascendingOdd ? x[1].real + x[3].real :
                                         x[3].real + x[1].real;
    const float oddImaginary = ascendingOdd ? x[1].imaginary + x[3].imaginary :
                                              x[3].imaginary + x[1].imaginary;
    const float oddRealDifference = x[1].real - x[3].real;
    const float oddImaginaryDifference = x[1].imaginary - x[3].imaginary;
    const float evenRealDifference = x[0].real - x[2].real;
    const float evenImaginaryDifference = x[0].imaginary - x[2].imaginary;
    const float evenReal = selector5 ? x[0].real + x[2].real : x[2].real + x[0].real;
    const float evenImaginary = selector5 ? x[0].imaginary + x[2].imaginary :
                                           x[2].imaginary + x[0].imaginary;
    y[0] = selector5 ? ComplexValue{evenReal + oddReal, evenImaginary + oddImaginary} :
                      ComplexValue{oddReal + evenReal, oddImaginary + evenImaginary};
    y[2] = {evenReal - oddReal, evenImaginary - oddImaginary};
    y[1] = {evenRealDifference + oddImaginaryDifference,
            evenImaginaryDifference - oddRealDifference};
    y[3] = {evenRealDifference - oddImaginaryDifference,
            evenImaginaryDifference + oddRealDifference};
}

// Lane-normalized radix8 portion of each native long kernel's C. All five
// constant pairs were read independently: 7F9B80/90, 7FCBE0/F0, 7F9D80/90,
// 7FA040/50, 7FA220/40. Each is 3F3504F4/BF3504F4, not the short-kernel value.
void stageEight(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float hp = fromBits(0x3f3504f4);
    const float hn = fromBits(0xbf3504f4);
    const float r04 = x[4].real + x[0].real;
    const float b04 = x[4].imaginary + x[0].imaginary;
    const float rd04 = x[0].real - x[4].real;
    const float bd04 = x[0].imaginary - x[4].imaginary;
    const float r26 = x[6].real + x[2].real;
    const float b26 = x[6].imaginary + x[2].imaginary;
    const float rd26 = x[2].real - x[6].real;
    const float bd26 = x[2].imaginary - x[6].imaginary;
    const float r15 = x[5].real + x[1].real;
    const float b15 = x[5].imaginary + x[1].imaginary;
    const float rd15 = x[1].real - x[5].real;
    const float bd15 = x[1].imaginary - x[5].imaginary;
    const float r37 = x[7].real + x[3].real;
    const float b37 = x[7].imaginary + x[3].imaginary;
    const float rd37 = x[3].real - x[7].real;
    const float bd37 = x[3].imaginary - x[7].imaginary;
    const float re = r26 + r04;
    const float be = b26 + b04;
    const float ro = r37 + r15;
    const float bo = b37 + b15;
    const float red = r04 - r26;
    const float bed = b04 - b26;
    const float rod = r15 - r37;
    const float bod = b15 - b37;
    const float rp = rd04 + bd26;
    const float rm = rd04 - bd26;
    const float bp = bd04 + rd26;
    const float bm = bd04 - rd26;
    const float diagonalA = (rd15 + bd37) * hp;
    const float diagonalB = (rd15 - bd37) * hn;
    const float diagonalC = (bd15 - rd37) * hp;
    const float diagonalD = (bd15 + rd37) * hn;
    const float diagonalAC = diagonalA + diagonalC;
    const float diagonalCA = diagonalC - diagonalA;
    const float diagonalDB = diagonalD + diagonalB;
    const float diagonalBD = diagonalB - diagonalD;
    y[0] = {re + ro, be + bo};
    y[4] = {re - ro, be - bo};
    y[2] = {red + bod, bed - rod};
    y[6] = {red - bod, bed + rod};
    y[1] = {rp + diagonalAC, bm + diagonalCA};
    y[5] = {rp - diagonalAC, bm - diagonalCA};
    y[3] = {rm + diagonalBD, bp + diagonalDB};
    y[7] = {rm - diagonalBD, bp - diagonalDB};
}

ComplexValue rotate(const ComplexValue x, float c, float s) noexcept
{
    const float cr = c * x.real;
    const float si = s * x.imaginary;
    const float ci = c * x.imaginary;
    const float sr = s * x.real;
    return {cr - si, ci + sr};
}

// The native SoA/AoSoA scratch is normalized to complex pairs. The first pass
// gathers four lanes with entry*8-byte offsets; selector5 gathers eight lanes
// with entry*16-byte offsets, then scatters branches at perm[sample]*2+branch.
// reverseBits(branch)*subLength and write natural branches in later stages.
ComplexValue load(const float* scratch, std::uint32_t index) noexcept
{
    return {scratch[index * 2], scratch[index * 2 + 1]};
}
void store(float* scratch, std::uint32_t index, ComplexValue value) noexcept
{
    scratch[index * 2] = value.real;
    scratch[index * 2 + 1] = value.imaginary;
}

const float* runStage(float* scratch, const float* table, const Stage& stage,
                      std::uint32_t length, float* outputReal,
                      float* outputImaginary, std::int32_t backend) noexcept
{
    const std::uint32_t subLength = stage.length / stage.radix;
    const std::uint32_t bits = stage.radix == 8 ? 3u : 2u;
    for (std::uint32_t base = 0; base < length; base += stage.length) {
        for (std::uint32_t j = 0; j < subLength; ++j) {
            ComplexValue x[8], y[8];
            x[0] = load(scratch, base + j);
            for (std::uint32_t branch = 1; branch < stage.radix; ++branch) {
                const std::size_t batch = j / stage.lanes;
                const std::size_t lane = j % stage.lanes;
                const float* const pair = table + batch * (stage.radix - 1) *
                    stage.lanes * 2 + (branch - 1) * stage.lanes * 2;
                const ComplexValue value = load(scratch,
                    base + reverseBits(branch, bits) * subLength + j);
                x[branch] = rotate(value, pair[lane], pair[stage.lanes + lane]);
            }
            if (stage.radix == 4)
                stageFour(x, y, backend == 5, stage.length == 16);
            else
                stageEight(x, y);
            for (std::uint32_t branch = 0; branch < stage.radix; ++branch) {
                const std::uint32_t index = base + branch * subLength + j;
                if (stage.length == length) {
                    outputReal[index] = y[branch].real;
                    outputImaginary[index] = y[branch].imaginary;
                } else {
                    store(scratch, index, y[branch]);
                }
            }
        }
    }
    return table + subLength * (stage.radix - 1) * 2;
}

void runLong(const float* real, const float* imaginary, float* outputReal,
             float* outputImaginary, const ComplexTransformPlan& plan,
             float* scratch, std::int32_t backend) noexcept
{
    const std::uint32_t exponent = static_cast<std::uint32_t>(plan.exponent);
    const std::uint32_t length = 1u << exponent;
    const std::uint32_t quarter = length / 4;
    const auto* const permutation = static_cast<const std::uint32_t*>(plan.permutationTable);
    const std::uint32_t inputWidth = backend == 5 ? 8u : 4u;
    const std::uint32_t inputScale = backend == 5 ? 4u : 2u;
    for (std::uint32_t sample = 0; sample < quarter; ++sample) {
        ComplexValue x[4], y[4];
        const std::uint32_t groupStart = sample & ~(inputWidth - 1u);
        const std::uint32_t inputBase = permutation[groupStart] * inputScale;
        const std::uint32_t inputIndex = inputBase + (sample & (inputWidth - 1u));
        for (std::uint32_t branch = 0; branch < 4; ++branch) {
            const std::uint32_t index = inputIndex + branch * quarter;
            x[branch] = {real[index], imaginary[index]};
        }
        firstFour(x, y);
        const std::uint32_t destination = permutation[sample] * 2u;
        for (std::uint32_t branch = 0; branch < 4; ++branch)
            store(scratch, destination + branch, y[branch]);
    }
    Stage stages[3];
    const std::size_t count = stagesFor(backend, exponent, stages);
    const auto* table = static_cast<const float*>(plan.stageCoefficients);
    for (std::size_t index = 0; index < count; ++index)
        table = runStage(scratch, table, stages[index], length,
                         outputReal, outputImaginary, backend);
}

// Captured DWORDs at 18072B220..18072B3DF, used only by Short64_2214B0.
constexpr std::uint32_t kSelector5ShortRotations[7][16] = {
    {0x3f800000,0x3f7ec46d,0x3f7b14be,0x3f74fa0b,0x3f6c835e,0x3f61c598,0x3f54db31,0x3f45e403,
     0x00000000,0xbdc8bd36,0xbe47c5c2,0xbe94a031,0xbec3ef15,0xbef15aea,0xbf0e39da,0xbf226799},
    {0x3f800000,0x3f7b14be,0x3f6c835e,0x3f54db31,0x3f3504f3,0x3f0e39da,0x3ec3ef15,0x3e47c5c2,
     0x00000000,0xbe47c5c2,0xbec3ef15,0xbf0e39da,0xbf3504f3,0xbf54db31,0xbf6c835e,0xbf7b14be},
    {0x3f800000,0x3f74fa0b,0x3f54db31,0x3f226799,0x3ec3ef15,0x3dc8bd36,0xbe47c5c2,0xbef15aea,
     0x00000000,0xbe94a031,0xbf0e39da,0xbf45e403,0xbf6c835e,0xbf7ec46d,0xbf7b14be,0xbf61c598},
    {0x3f800000,0x3f6c835e,0x3f3504f3,0x3ec3ef15,0x00000000,0xbec3ef15,0xbf3504f3,0xbf6c835e,
     0x00000000,0xbec3ef15,0xbf3504f3,0xbf6c835e,0xbf800000,0xbf6c835e,0xbf3504f3,0xbec3ef15},
    {0x3f800000,0x3f61c598,0x3f0e39da,0x3dc8bd36,0xbec3ef15,0xbf45e403,0xbf7b14be,0xbf74fa0b,
     0x00000000,0xbef15aea,0xbf54db31,0xbf7ec46d,0xbf6c835e,0xbf226799,0xbe47c5c2,0x3e94a031},
    {0x3f800000,0x3f54db31,0x3ec3ef15,0xbe47c5c2,0xbf3504f3,0xbf7b14be,0xbf6c835e,0xbf0e39da,
     0x00000000,0xbf0e39da,0xbf6c835e,0xbf7b14be,0xbf3504f3,0xbe47c5c2,0x3ec3ef15,0x3f54db31},
    {0x3f800000,0x3f45e403,0x3e47c5c2,0xbef15aea,0xbf6c835e,0xbf74fa0b,0xbf0e39da,0x3dc8bd36,
     0x00000000,0xbf226799,0xbf7b14be,0xbf61c598,0xbec3ef15,0x3e94a031,0x3f54db31,0x3f7ec46d}
};

// Eight-point portions of 2214B0.c. Both diagonal products round BEFORE
// their sum/difference (VMULPS then VADDPS/VSUBPS); no FMA is used.
void shortEight(const ComplexValue* x, ComplexValue* y) noexcept
{
    const float h = fromBits(0x3f3504f3); // DAT_18072B3E0
    const float r04 = x[0].real + x[4].real;
    const float r62 = x[6].real + x[2].real;
    const float r15 = x[1].real + x[5].real;
    const float r73 = x[7].real + x[3].real;
    const float rd04 = x[0].real - x[4].real;
    const float rd62 = x[6].real - x[2].real;
    const float rd15 = x[1].real - x[5].real;
    const float rd73 = x[7].real - x[3].real;
    const float b04 = x[0].imaginary + x[4].imaginary;
    const float b62 = x[6].imaginary + x[2].imaginary;
    const float b15 = x[1].imaginary + x[5].imaginary;
    const float b73 = x[7].imaginary + x[3].imaginary;
    const float bd04 = x[0].imaginary - x[4].imaginary;
    const float bd62 = x[6].imaginary - x[2].imaginary;
    const float bd15 = x[1].imaginary - x[5].imaginary;
    const float bd73 = x[7].imaginary - x[3].imaginary;
    const float rEven = r04 + r62;
    const float rEvenDifference = r04 - r62;
    const float rOdd = r73 + r15;
    const float rOddDifference = r73 - r15;
    const float bEven = b04 + b62;
    const float bEvenDifference = b04 - b62;
    const float bOdd = b73 + b15;
    const float bOddDifference = b73 - b15;
    const float r15h = rd15 * h;
    const float r73h = rd73 * h;
    const float b15h = bd15 * h;
    const float b73h = bd73 * h;
    const float diagonalRPlus = r73h + r15h;
    const float diagonalRMinus = r73h - r15h;
    const float diagonalBPlus = b73h + b15h;
    const float diagonalBMinus = b73h - b15h;
    const float rPlus = rd04 + diagonalRPlus;
    const float rMinus = rd04 - diagonalRPlus;
    const float bPlus = bd04 + diagonalBPlus;
    const float bMinus = bd04 - diagonalBPlus;
    const float rCrossPlus = rd62 + diagonalRMinus;
    const float rCrossMinus = diagonalRMinus - rd62;
    const float bCrossPlus = bd62 + diagonalBMinus;
    const float bCrossMinus = diagonalBMinus - bd62;
    y[0] = {rEven + rOdd, bEven + bOdd};
    y[4] = {rEven - rOdd, bEven - bOdd};
    y[2] = {rEvenDifference - bOddDifference, bEvenDifference + rOddDifference};
    y[6] = {rEvenDifference + bOddDifference, bEvenDifference - rOddDifference};
// 2214B0.c pairs the odd output rows as (1,5) and (3,7) during
// the transpose. Its final stores fix the natural order shown here.
    y[1] = {rPlus - bCrossPlus, bPlus + rCrossPlus};
    y[3] = {rMinus - bCrossMinus, bMinus + rCrossMinus};
    y[5] = {rMinus + bCrossMinus, bMinus - rCrossMinus};
    y[7] = {rPlus + bCrossPlus, bPlus - rCrossPlus};
}

void runShort64(const float* real, const float* imaginary,
                 float* outputReal, float* outputImaginary) noexcept
{
    ComplexValue rows[8][8];
    for (std::uint32_t lane = 0; lane < 8; ++lane) {
        ComplexValue x[8], y[8];
        for (std::uint32_t row = 0; row < 8; ++row)
            x[row] = {real[row * 8 + lane], imaginary[row * 8 + lane]};
        shortEight(x, y);
        for (std::uint32_t row = 0; row < 8; ++row)
            rows[row][lane] = y[row];
    }
    // 2214B0.c transposes to one vector per input sample; each vector's
    // eight lanes are first-pass frequencies. Sample0 is not rotated, but
    // frequency0 in samples1..7 DOES execute the captured 1/+0 products.
    for (std::uint32_t sample = 1; sample < 8; ++sample) {
        for (std::uint32_t frequency = 0; frequency < 8; ++frequency)
            rows[frequency][sample] = rotate(rows[frequency][sample],
                fromBits(kSelector5ShortRotations[sample - 1][frequency]),
                fromBits(kSelector5ShortRotations[sample - 1][frequency + 8]));
    }
    for (std::uint32_t row = 0; row < 8; ++row) {
        ComplexValue y[8];
        shortEight(rows[row], y);
        for (std::uint32_t lane = 0; lane < 8; ++lane) {
            outputReal[lane * 8 + row] = y[lane].real;
            outputImaginary[lane * 8 + row] = y[lane].imaginary;
        }
    }
}

std::int32_t createSelectedPlan(void** output, std::uint32_t exponent,
                                std::int32_t option, std::int32_t hint)
{
    const std::int32_t backend = NativeAnalysisBackendSelector();
    if (backend >= 1 && backend <= 5)
        return CreateOwnedIntermediateAnalysisPlan(output, exponent, option, hint, backend);
    return NativeMidsizeAnalysisInitializationBindings().initializePlan(
        output, exponent, option, hint);
}

template<std::int32_t Backend>
void runSelected(float* real, float* imaginary, float* outputReal,
                  float* outputImaginary, void* plan, void* workspace)
{
    // Original ForwardComplex_4B17C0 discards the backend's returned status.
    (void)RunIntermediateAnalysisForward(real, imaginary, outputReal,
        outputImaginary, static_cast<ComplexTransformPlan*>(plan), workspace, Backend);
}

}  // namespace

std::int32_t CreateOwnedIntermediateAnalysisPlan(
    void** output, std::uint32_t exponent, std::int32_t option,
    std::int32_t hint, std::int32_t backend)
{
    if (output == nullptr)
        return -8;
    if (backend < 1 || backend > 5 || (exponent != 6 && exponent != 9))
        return -15;
    if (option != 8)
        return -16;
    const std::size_t length = std::size_t{1} << exponent;
    const bool small = backend == 5 && exponent == 6;
    // Size queries 294B60/294F70/295380/295780/295B80; all reached long
    // paths have the same bounds, but selector5 exponent6 is exactly 0xD0.
    const std::size_t bytes = small ? 0xd0u :
        ((length * 8 + 0x47) & ~std::size_t{63}) +
        ((length + 0x43) & ~std::size_t{63}) + 0x100;
    void* const allocation = ::operator new(bytes, std::align_val_t{kAlignment}, std::nothrow);
    if (allocation == nullptr)
        return -9;
    std::memset(allocation, 0, kPrefixBytes);
    auto* const plan = ::new (allocation) ComplexTransformPlan;
    plan->kind = 4;
    plan->exponent = static_cast<std::int32_t>(exponent);
    plan->reserved_14 = static_cast<std::uint32_t>(hint);
    if (!small) {
        // Permutation1B0F80/1B7B60: reverse all N/4 indices, multiply by2,
        // write the zero sentinel, then align the following table to64.
        const std::uint32_t quarter = static_cast<std::uint32_t>(length / 4);
        auto* const permutation = ::new (static_cast<void*>(
            static_cast<unsigned char*>(allocation) + kPrefixBytes))
            std::uint32_t[quarter + 1];
        for (std::uint32_t index = 0; index < quarter; ++index)
            permutation[index] = reverseBits(index, exponent - 2) * 2;
        permutation[quarter] = 0;
        plan->permutationTable = permutation;
        void* const coefficientStorage = aligned64(permutation + quarter + 1);
        const auto coefficientOffset = static_cast<unsigned char*>(coefficientStorage) -
            static_cast<unsigned char*>(allocation);
        plan->stageCoefficients = ::new (coefficientStorage)
            float[(bytes - static_cast<std::size_t>(coefficientOffset)) / sizeof(float)];
        Stage stages[3];
        const std::size_t count = stagesFor(backend, exponent, stages);
        auto* coefficients = static_cast<float*>(plan->stageCoefficients);
        for (std::size_t index = 0; index < count; ++index)
            coefficients = buildStage(coefficients, stages[index]);
        plan->workspaceBytes = static_cast<std::int32_t>((length * 8 + 63) & ~std::size_t{63});
    }
    // Owned factories 23F710/23F840/23F970/23FAA0/23FBD0 and wrappers
    // 1E7320/1E7370/1E73C0/1E7410/1E7460 set owned+1C/base+28/kind5.
    plan->reserved_1c[0] = 1;
    std::memcpy(static_cast<unsigned char*>(allocation) + 0x28,
                &allocation, sizeof(allocation));
    plan->kind = 5;
    *output = plan;
    return 0;
}

std::int32_t RunIntermediateAnalysisForward(
    const float* real, const float* imaginary, float* outputReal,
    float* outputImaginary, ComplexTransformPlan* plan, void* workspace,
    std::int32_t backend)
{
    // Reached unscaled branches of Forward1_1E5430, Forward2_1E56A0,
    // Forward3_1E5910, Forward4_1E5BA0 and Forward5_1E5D90.
    if (plan == nullptr)
        return -8;
    if (plan->kind != 5)
        return -17;
    if (real == nullptr || imaginary == nullptr || outputReal == nullptr || outputImaginary == nullptr)
        return -8;
    if (backend < 1 || backend > 5 || (plan->exponent != 6 && plan->exponent != 9))
        return -15;
    if (plan->scaleEnabled != 0)
        return -16;
    if (backend == 5 && plan->exponent == 6) {
        runShort64(real, imaginary, outputReal, outputImaginary);
        return 0;
    }
    void* allocated = nullptr;
    if (workspace == nullptr) {
        allocated = ::operator new(static_cast<std::size_t>(plan->workspaceBytes) + 64,
            std::align_val_t{kAlignment}, std::nothrow);
        if (allocated == nullptr)
            return -9;
        workspace = allocated;
    }
    void* const alignedWorkspace = aligned64(workspace);
    auto* const scratch = ::new (alignedWorkspace)
        float[static_cast<std::size_t>(plan->workspaceBytes) / sizeof(float)];
    runLong(real, imaginary, outputReal, outputImaginary, *plan, scratch, backend);
    if (allocated != nullptr)
        ::operator delete(allocated, std::align_val_t{kAlignment});
    return 0;
}

const AnalysisInitializationBindings&
NativeCompleteAnalysisInitializationBindings() noexcept
{
    static const AnalysisInitializationBindings bindings = [] {
        AnalysisInitializationBindings value = NativeMidsizeAnalysisInitializationBindings();
        value.initializePlan = createSelectedPlan;
        value.releasePlan = DestroyOwnedMidsizeBackendZeroPlan;
        value.allocateWorkspace = allocateWorkspace;
        value.releaseWorkspace = releaseWorkspace;
        return value;
    }();
    return bindings;
}

void BindNativeCompleteAnalysisForward(AnalysisNumericalBindings& bindings) noexcept
{
    switch (NativeAnalysisBackendSelector()) {
    case 1: bindings.complex.forwardDispatch = runSelected<1>; break;
    case 2: bindings.complex.forwardDispatch = runSelected<2>; break;
    case 3: bindings.complex.forwardDispatch = runSelected<3>; break;
    case 4: bindings.complex.forwardDispatch = runSelected<4>; break;
    case 5: bindings.complex.forwardDispatch = runSelected<5>; break;
    default: BindNativeMidsizeAnalysisForward(bindings); break;
    }
}

}  // namespace catb::aac::recovered
