#include "pam_scalar_math.h"
#include "detail/portable_numeric.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

// Original 634690 grid: the mantissa SHR/ADC index reaches exactly 0..256.
constexpr std::uint32_t kPowerReciprocalWords[] = {
    0x00000000U, 0x40000000U, 0xe01fe020U, 0x3fffe01fU, 0x01fc07f0U, 0x3fffc07fU, 0xaa01fa12U, 0x3fffa11cU,
    0x1f81f820U, 0x3fff81f8U, 0xaca0dbb5U, 0x3fff6310U, 0x9e4a4271U, 0x3fff4465U, 0x44230ab5U, 0x3fff25f6U,
    0xf07c1f08U, 0x3fff07c1U, 0xf8458e02U, 0x3ffee9c7U, 0xb301ecc0U, 0x3ffecc07U, 0x7aba01ebU, 0x3ffeae80U,
    0xabf0b767U, 0x3ffe9131U, 0xa59750e4U, 0x3ffe741aU, 0xc901e574U, 0x3ffe573aU, 0x79dc1a73U, 0x3ffe3a91U,
    0x1e1e1e1eU, 0x3ffe1e1eU, 0x1e01e01eU, 0x3ffe01e0U, 0xe3f8868aU, 0x3ffde5d6U, 0xdca01dcaU, 0x3ffdca01U,
    0x76b981dbU, 0x3ffdae60U, 0x231e7f8aU, 0x3ffd92f2U, 0x54b82c34U, 0x3ffd77b6U, 0x807572b2U, 0x3ffd5cacU,
    0x1d41d41dU, 0x3ffd41d4U, 0xa3fc5b1aU, 0x3ffd272cU, 0x8f6ec074U, 0x3ffd0cb5U, 0x5c44bfc6U, 0x3ffcf26eU,
    0x89039b0bU, 0x3ffcd856U, 0x9601cbe7U, 0x3ffcbe6dU, 0x055ee191U, 0x3ffca4b3U, 0x5afb8a42U, 0x3ffc8b26U,
    0x1c71c71cU, 0x3ffc71c7U, 0xd10d4986U, 0x3ffc5894U, 0x01c3f8f0U, 0x3ffc3f8fU, 0x392ea01cU, 0x3ffc26b5U,
    0x0381c0e0U, 0x3ffc0e07U, 0xee868d8bU, 0x3ffbf583U, 0x899406f7U, 0x3ffbdd2bU, 0x65883e7bU, 0x3ffbc4fdU,
    0x14c1bad0U, 0x3ffbacf9U, 0x2b18ff23U, 0x3ffb951eU, 0x3dda338bU, 0x3ffb7d6cU, 0xe3beee05U, 0x3ffb65e2U,
    0xb4e81b4fU, 0x3ffb4e81U, 0x4ad806ceU, 0x3ffb3748U, 0x406c80d9U, 0x3ffb2036U, 0x31d922a4U, 0x3ffb094bU,
    0xbca1af28U, 0x3ffaf286U, 0x7f94905eU, 0x3ffadbe8U, 0x1ac5701bU, 0x3ffac570U, 0x2f87ebfdU, 0x3ffaaf1dU,
    0x606a63beU, 0x3ffa98efU, 0x5130e159U, 0x3ffa82e6U, 0xa6d01a6dU, 0x3ffa6d01U, 0x07688a4aU, 0x3ffa5741U,
    0x1a41a41aU, 0x3ffa41a4U, 0x87c51ca0U, 0x3ffa2c2aU, 0xf97a4b02U, 0x3ffa16d3U, 0x1a01a01aU, 0x3ffa01a0U,
    0x951033d9U, 0x3ff9ec8eU, 0x176b682dU, 0x3ff9d79fU, 0x4ee4a102U, 0x3ff9c2d1U, 0xea5510daU, 0x3ff9ae24U,
    0x9999999aU, 0x3ff99999U, 0x0d8ec0ffU, 0x3ff9852fU, 0xf80cb872U, 0x3ff970e4U, 0x0be377aeU, 0x3ff95cbbU,
    0xfcd6e9e0U, 0x3ff948b0U, 0x7f9b2ce6U, 0x3ff934c6U, 0x49d0e229U, 0x3ff920fbU, 0x120190d5U, 0x3ff90d4fU,
    0x8f9c18faU, 0x3ff8f9c1U, 0x7af1373fU, 0x3ff8e652U, 0x8d3018d3U, 0x3ff8d301U, 0x8062ff3aU, 0x3ff8bfceU,
    0x0f6bf3aaU, 0x3ff8acb9U, 0xf601899cU, 0x3ff899c0U, 0xf0abb04aU, 0x3ff886e5U, 0xbcc092b9U, 0x3ff87427U,
    0x18618618U, 0x3ff86186U, 0xc2780614U, 0x3ff84f00U, 0x7ab2beddU, 0x3ff83c97U, 0x0182a4a0U, 0x3ff82a4aU,
    0x18181818U, 0x3ff81818U, 0x80601806U, 0x3ff80601U, 0xfd017f40U, 0x3ff7f405U, 0x515a4f1dU, 0x3ff7e225U,
    0x417d05f4U, 0x3ff7d05fU, 0x922e017cU, 0x3ff7beb3U, 0x08e0ecc3U, 0x3ff7ad22U, 0x6bb6398bU, 0x3ff79baaU,
    0x8178a4c8U, 0x3ff78a4cU, 0x119ac60dU, 0x3ff77908U, 0xe434a9b1U, 0x3ff767dcU, 0xc201756dU, 0x3ff756caU,
    0x745d1746U, 0x3ff745d1U, 0xc541fe8dU, 0x3ff734f0U, 0x7f46debcU, 0x3ff72428U, 0x6d9c7c09U, 0x3ff71378U,
    0x5c0b8170U, 0x3ff702e0U, 0x16f26017U, 0x3ff6f260U, 0x6b4337c7U, 0x3ff6e1f7U, 0x2681c861U, 0x3ff6d1a6U,
    0x16c16c17U, 0x3ff6c16cU, 0x0aa31a3dU, 0x3ff6b149U, 0xd1537290U, 0x3ff6a13cU, 0x3a88d0c0U, 0x3ff69147U,
    0x16816817U, 0x3ff68168U, 0x3601671aU, 0x3ff6719fU, 0x6a5122f9U, 0x3ff661ecU, 0x853b4aa3U, 0x3ff6524fU,
    0x590b2164U, 0x3ff642c8U, 0xb88ac0deU, 0x3ff63356U, 0x77016240U, 0x3ff623faU, 0x6831ae94U, 0x3ff614b3U,
    0x60581606U, 0x3ff60581U, 0x34292dfcU, 0x3ff5f664U, 0xb8d015e7U, 0x3ff5e75bU, 0xc3ece2a5U, 0x3ff5d867U,
    0x2b931057U, 0x3ff5c988U, 0xc647fa91U, 0x3ff5babcU, 0x6b015ac0U, 0x3ff5ac05U, 0xf123ccaaU, 0x3ff59d61U,
    0x308158edU, 0x3ff58ed2U, 0x01580560U, 0x3ff58056U, 0x3c506b3aU, 0x3ff571edU, 0xba7c52e2U, 0x3ff56397U,
    0x55555555U, 0x3ff55555U, 0xe6bb82feU, 0x3ff54725U, 0x48f40febU, 0x3ff53909U, 0x56a8054bU, 0x3ff52affU,
    0xeae2f815U, 0x3ff51d07U, 0xe111c4c5U, 0x3ff50f22U, 0x15015015U, 0x3ff50150U, 0x62dd4c9bU, 0x3ff4f38fU,
    0xa72f0539U, 0x3ff4e5e0U, 0xbedc2c4cU, 0x3ff4d843U, 0x8725af6eU, 0x3ff4cab8U, 0xdda68fe1U, 0x3ff4bd3eU,
    0xa052bf5bU, 0x3ff4afd6U, 0xad76014aU, 0x3ff4a27fU, 0xe3b2d067U, 0x3ff49539U, 0x22014880U, 0x3ff48805U,
    0x47ae147bU, 0x3ff47ae1U, 0x34596066U, 0x3ff46dceU, 0xc7f5cf9aU, 0x3ff460cbU, 0xe2c776caU, 0x3ff453d9U,
    0x6562d9fbU, 0x3ff446f8U, 0x30abee4dU, 0x3ff43a27U, 0x25d51f87U, 0x3ff42d66U, 0x265e5951U, 0x3ff420b5U,
    0x14141414U, 0x3ff41414U, 0xd10e6566U, 0x3ff40782U, 0x3fb013fbU, 0x3ff3fb01U, 0x42a5af07U, 0x3ff3ee8fU,
    0xbce4a902U, 0x3ff3e22cU, 0x91aa75c6U, 0x3ff3d5d9U, 0xa47babe7U, 0x3ff3c995U, 0xd9232955U, 0x3ff3bd60U,
    0x13b13b14U, 0x3ff3b13bU, 0x387ac822U, 0x3ff3a524U, 0x2c187f63U, 0x3ff3991cU, 0xd366088eU, 0x3ff38d22U,
    0x13813814U, 0x3ff38138U, 0xd1c945eeU, 0x3ff3755bU, 0xf3de0748U, 0x3ff3698dU, 0x5f9f2af8U, 0x3ff35dceU,
    0xfb2b78c1U, 0x3ff3521cU, 0xace01346U, 0x3ff34679U, 0x5b57bcb2U, 0x3ff33ae4U, 0xed6a1dfaU, 0x3ff32f5cU,
    0x4a2b10bfU, 0x3ff323e3U, 0x58e9ebb6U, 0x3ff31877U, 0x0130d190U, 0x3ff30d19U, 0x2ac40260U, 0x3ff301c8U,
    0xbda12f68U, 0x3ff2f684U, 0xa1fed14bU, 0x3ff2eb4eU, 0xc04b8097U, 0x3ff2e025U, 0x012d50a0U, 0x3ff2d50aU,
    0x4d812ca0U, 0x3ff2c9fbU, 0x8e5a3711U, 0x3ff2bef9U, 0xad012b40U, 0x3ff2b404U, 0x92f3c105U, 0x3ff2a91cU,
    0x29e4129eU, 0x3ff29e41U, 0x5bb804a5U, 0x3ff29372U, 0x1288b013U, 0x3ff288b0U, 0x38a1ce4dU, 0x3ff27dfaU,
    0xb8812735U, 0x3ff27350U, 0x7cd60127U, 0x3ff268b3U, 0x708092f1U, 0x3ff25e22U, 0x7e9177b2U, 0x3ff2539dU,
    0x92492492U, 0x3ff24924U, 0x9717605bU, 0x3ff23eb7U, 0x789abcdfU, 0x3ff23456U, 0x22a0122aU, 0x3ff22a01U,
    0x8121fb78U, 0x3ff21fb7U, 0x804855e6U, 0x3ff21579U, 0x0c67c0d9U, 0x3ff20b47U, 0x12012012U, 0x3ff20120U,
    0x7dc11f70U, 0x3ff1f704U, 0x3c7fb84cU, 0x3ff1ecf4U, 0x3b3fb874U, 0x3ff1e2efU, 0x672e4abdU, 0x3ff1d8f5U,
    0xada2811dU, 0x3ff1cf06U, 0xfc1ce059U, 0x3ff1c522U, 0x4046ed29U, 0x3ff1bb4aU, 0x67f2bae3U, 0x3ff1b17cU,
    0x611a7b96U, 0x3ff1a7b9U, 0x19e0119eU, 0x3ff19e01U, 0x808ca29cU, 0x3ff19453U, 0x83902bdbU, 0x3ff18ab0U,
    0x11811812U, 0x3ff18118U, 0x191bd684U, 0x3ff1778aU, 0x89427379U, 0x3ff16e06U, 0x50fc3201U, 0x3ff1648dU,
    0x5f75270dU, 0x3ff15b1eU, 0xa3fdd5c9U, 0x3ff151b9U, 0x0e0acd3bU, 0x3ff1485fU, 0x8d344724U, 0x3ff13f0eU,
    0x1135c811U, 0x3ff135c8U, 0x89edc0acU, 0x3ff12c8bU, 0xe75d3033U, 0x3ff12358U, 0x19a74826U, 0x3ff11a30U,
    0x11111111U, 0x3ff11111U, 0xbe011080U, 0x3ff107fbU, 0x10fef011U, 0x3ff0fef0U, 0xfab325a2U, 0x3ff0f5edU,
    0x6be69c90U, 0x3ff0ecf5U, 0x55826011U, 0x3ff0e406U, 0xa88f4696U, 0x3ff0db20U, 0x56359e3aU, 0x3ff0d244U,
    0x4fbcda3bU, 0x3ff0c971U, 0x868b4171U, 0x3ff0c0a7U, 0xec259dc8U, 0x3ff0b7e6U, 0x722eecb5U, 0x3ff0af2fU,
    0x0a6810a7U, 0x3ff0a681U, 0xa6af8360U, 0x3ff09ddbU, 0x39010954U, 0x3ff0953fU, 0xb37565e2U, 0x3ff08cabU,
    0x08421084U, 0x3ff08421U, 0x29b8eae2U, 0x3ff07b9fU, 0x0a47f7c6U, 0x3ff07326U, 0x9c7912fbU, 0x3ff06ab5U,
    0xd2f1a9fcU, 0x3ff0624dU, 0xa0727586U, 0x3ff059eeU, 0xf7d73404U, 0x3ff05197U, 0xcc1664c5U, 0x3ff04949U,
    0x10410410U, 0x3ff04104U, 0xb78247fcU, 0x3ff038c6U, 0xb51f5e1aU, 0x3ff03091U, 0xfc7729e9U, 0x3ff02864U,
    0x81020408U, 0x3ff02040U, 0x36517a37U, 0x3ff01824U, 0x10101010U, 0x3ff01010U, 0x02010080U, 0x3ff00804U,
    0x00000000U, 0x3ff00000U};

// Original 7231F0 logarithm grid, paired with the reciprocal grid above.
constexpr std::uint32_t kPowerLogWords[] = {
    0x00000000U, 0x00000000U, 0xa2b10bc0U, 0x3f6ff00aU, 0x6b106789U, 0x3f7fe02aU, 0x5f810a77U, 0x3f87dc47U,
    0xb0fc03e4U, 0x3f8fc0a8U, 0x4346a575U, 0x3f93cea4U, 0x07d5b11bU, 0x3f97b91bU, 0x27af9198U, 0x3f9b9fc0U,
    0x0e783300U, 0x3f9f829bU, 0x8923d980U, 0x3fa1b0d9U, 0xb9febd60U, 0x3fa39e87U, 0xafc8e4d5U, 0x3fa58a5bU,
    0xf632dcfcU, 0x3fa77458U, 0x0ec8e3ebU, 0x3fa95c83U, 0x711971bfU, 0x3fab42ddU, 0x8adb0b52U, 0x3fad276bU,
    0xc01162a6U, 0x3faf0a30U, 0x3598e471U, 0x3fb07598U, 0xeea37ae1U, 0x3fb16536U, 0x2f0a1417U, 0x3fb253f6U,
    0x961bd1d1U, 0x3fb341d7U, 0xbea646f0U, 0x3fb42edcU, 0x3f06183fU, 0x3fb51b07U, 0xa93750c4U, 0x3fb60658U,
    0x8ae56b4cU, 0x3fb6f0d2U, 0x6d7b12cdU, 0x3fb7da76U, 0xd6319b21U, 0x3fb8c345U, 0x462033adU, 0x3fb9ab42U,
    0x3a4ad563U, 0x3fba926dU, 0x2bb0eda1U, 0x3fbb78c8U, 0x8f5bc743U, 0x3fbc5e54U, 0xd66cb35dU, 0x3fbd4313U,
    0x6e2af2e6U, 0x3fbe2707U, 0xc01162a6U, 0x3fbf0a30U, 0x31dbeabbU, 0x3fbfec91U, 0x12ca596eU, 0x3fc06715U,
    0x7cd08e59U, 0x3fc0d77eU, 0x846742acU, 0x3fc14785U, 0xd52f67a0U, 0x3fc1b72aU, 0x190a5acbU, 0x3fc2266fU,
    0xf81ff523U, 0x3fc29552U, 0x18e47fd3U, 0x3fc303d7U, 0x201e8f74U, 0x3fc371fcU, 0xb0ecc62aU, 0x3fc3dfc2U,
    0x6ccb7d1eU, 0x3fc44d2bU, 0xf39a55e5U, 0x3fc4ba36U, 0xe3a1b438U, 0x3fc526e5U, 0xd9982086U, 0x3fc59338U,
    0x70a793d4U, 0x3fc5ff30U, 0x4272ad51U, 0x3fc66acdU, 0xe719d21dU, 0x3fc6d60fU, 0xf54037a5U, 0x3fc740f8U,
    0x0210d909U, 0x3fc7ab89U, 0xa14357ebU, 0x3fc815c0U, 0x6520c911U, 0x3fc87fa0U, 0xde886d41U, 0x3fc8e928U,
    0x9cf456b4U, 0x3fc9525aU, 0x2e7dfb83U, 0x3fc9bb36U, 0x1fe2b563U, 0x3fca23bcU, 0xfc882f19U, 0x3fca8becU,
    0x4e80bff3U, 0x3fcaf3c9U, 0x9e8fb5a4U, 0x3fcb5b51U, 0x742d8cd6U, 0x3fcbc286U, 0x558c18c1U, 0x3fcc2968U,
    0xc79a9a22U, 0x3fcc8ff7U, 0x4e09c5dcU, 0x3fccf635U, 0x6b4fbb91U, 0x3fcd5c21U, 0xa0abec7dU, 0x3fcdc1bcU,
    0x6e2af2e6U, 0x3fce2707U, 0x52aa5a60U, 0x3fce8c02U, 0xcbdc5936U, 0x3fcef0adU, 0x564b7b37U, 0x3fcf550aU,
    0x6d5e3e2bU, 0x3fcfb918U, 0x45ad501dU, 0x3fd00e6cU, 0x94b4d041U, 0x3fd04025U, 0x5fcd590dU, 0x3fd071b8U,
    0xe27390e3U, 0x3fd0a324U, 0x579ab74bU, 0x3fd0d46bU, 0xf9ae4ad5U, 0x3fd1058bU, 0x0293a8b0U, 0x3fd13687U,
    0xababa60eU, 0x3fd1675cU, 0x2dd4236fU, 0x3fd1980dU, 0xc16999fbU, 0x3fd1c898U, 0x9e48a2f3U, 0x3fd1f8ffU,
    0xfbcf7966U, 0x3fd22941U, 0x10df763aU, 0x3fd25960U, 0x13de86a3U, 0x3fd2895aU, 0x3ab89d25U, 0x3fd2b930U,
    0xbae11d31U, 0x3fd2e8e2U, 0xc9544185U, 0x3fd31871U, 0x9a987d55U, 0x3fd347ddU, 0x62bfd85bU, 0x3fd37726U,
    0x556945eaU, 0x3fd3a64cU, 0xa5c1f710U, 0x3fd3d54fU, 0x8686a7e4U, 0x3fd40430U, 0x2a04e814U, 0x3fd432efU,
    0xc21c5ec2U, 0x3fd4618bU, 0x804009d1U, 0x3fd49006U, 0x957778a1U, 0x3fd4be5fU, 0x3260026aU, 0x3fd4ec97U,
    0x872df82dU, 0x3fd51aadU, 0xc3add263U, 0x3fd548a2U, 0x17455a6cU, 0x3fd57677U, 0xb0f4cfe2U, 0x3fd5a42aU,
    0xbf5809caU, 0x3fd5d1bdU, 0x70a793d4U, 0x3fd5ff30U, 0xf2b9c795U, 0x3fd62c82U, 0x7303e1f3U, 0x3fd659b5U,
    0x1e9b14afU, 0x3fd686c8U, 0x2235943eU, 0x3fd6b3bbU, 0xaa2ba1e4U, 0x3fd6e08eU, 0xe2789236U, 0x3fd70d42U,
    0xf6bbd007U, 0x3fd739d7U, 0x1239dbcfU, 0x3fd7664eU, 0x5fdd47a2U, 0x3fd792a5U, 0x0a37afc0U, 0x3fd7bedeU,
    0x3b82afc3U, 0x3fd7eaf8U, 0x1da0d496U, 0x3fd816f4U, 0xda1e8b17U, 0x3fd842d1U, 0x9a330ba0U, 0x3fd86e91U,
    0x86c1425bU, 0x3fd89a33U, 0xc858b48bU, 0x3fd8c5b7U, 0x873662c7U, 0x3fd8f11eU, 0xeb45a83eU, 0x3fd91c67U,
    0x1c2116fbU, 0x3fd94794U, 0x41135158U, 0x3fd972a3U, 0x8117e08bU, 0x3fd99d95U, 0x02dc0863U, 0x3fd9c86bU,
    0xecbf984cU, 0x3fd9f323U, 0x64d5b995U, 0x3fda1dc0U, 0x90e5bb0aU, 0x3fda4840U, 0x966bd9eaU, 0x3fda72a4U,
    0x9a9a084aU, 0x3fda9cecU, 0xc258b0e4U, 0x3fdac718U, 0x3247786bU, 0x3fdaf129U, 0x0ebdfc5bU, 0x3fdb1b1eU,
    0x7bcc8f63U, 0x3fdb44f7U, 0x9d3cf35eU, 0x3fdb6eb5U, 0x969310fbU, 0x3fdb9858U, 0x8b0dad0aU, 0x3fdbc1e0U,
    0x9da71b7cU, 0x3fdbeb4dU, 0xf115f027U, 0x3fdc149fU, 0xa7cdad4dU, 0x3fdc3dd7U, 0xe3ff6ff8U, 0x3fdc66f4U,
    0xc79a9a22U, 0x3fdc8ff7U, 0x744d7acaU, 0x3fdcb8e0U, 0x0b85f3ebU, 0x3fdce1afU, 0xae721e64U, 0x3fdd0a63U,
    0x7e00ebd5U, 0x3fdd32feU, 0x9ae2c684U, 0x3fdd5b7fU, 0x258a2f3eU, 0x3fdd83e7U, 0x3e2c5954U, 0x3fddac35U,
    0x04c1c4a1U, 0x3fddd46aU, 0x9906d5b5U, 0x3fddfc85U, 0x1a7c6c26U, 0x3fde2488U, 0xa8687704U, 0x3fde4c71U,
    0x61d68788U, 0x3fde7442U, 0x659861f5U, 0x3fde9bfaU, 0xd2468cc0U, 0x3fdec399U, 0xc640ddf4U, 0x3fdeeb20U,
    0x5faf06edU, 0x3fdf128fU, 0xbc811e5cU, 0x3fdf39e5U, 0xfa7028acU, 0x3fdf6123U, 0x36fe9ec2U, 0x3fdf884aU,
    0x8f78f31fU, 0x3fdfaf58U, 0x20f61572U, 0x3fdfd64fU, 0x0857f498U, 0x3fdffd2eU, 0xb125ff8aU, 0x3fe011faU,
    0xa5a5d0ffU, 0x3fe02552U, 0xefce633bU, 0x3fe0389eU, 0x9da926d2U, 0x3fe04bdfU, 0xbd26459cU, 0x3fe05f14U,
    0x5c1cdf40U, 0x3fe0723eU, 0x884b450eU, 0x3fe0855cU, 0x4f573521U, 0x3fe0986fU, 0xbece14d2U, 0x3fe0ab76U,
    0xe4252a83U, 0x3fe0be72U, 0xccb9d6b8U, 0x3fe0d163U, 0x85d1cc8cU, 0x3fe0e449U, 0x1c9b497dU, 0x3fe0f724U,
    0x9e2d4c97U, 0x3fe109f3U, 0x1787ccf8U, 0x3fe11cb8U, 0x9593efbcU, 0x3fe12f71U, 0x25243d45U, 0x3fe14220U,
    0xd2f4d5eaU, 0x3fe154c3U, 0xababa60eU, 0x3fe1675cU, 0xbbd899a1U, 0x3fe179eaU, 0x0ff5cf06U, 0x3fe18c6eU,
    0xb467c96fU, 0x3fe19ee6U, 0xb57da29fU, 0x3fe1b154U, 0x1f713c25U, 0x3fe1c3b8U, 0xfe677003U, 0x3fe1d610U,
    0x5e7040d0U, 0x3fe1e85fU, 0x4b87094cU, 0x3fe1faa3U, 0xd192ab6eU, 0x3fe20cdcU, 0xfc65beecU, 0x3fe21f0bU,
    0xd7bebf43U, 0x3fe23130U, 0x6f483934U, 0x3fe2434bU, 0xce98f7cbU, 0x3fe2555bU, 0x013430e0U, 0x3fe26762U,
    0x1289b11bU, 0x3fe2795eU, 0x0df60783U, 0x3fe28b50U, 0xfec2b08bU, 0x3fe29d37U, 0xf02640adU, 0x3fe2af15U,
    0xed448e8cU, 0x3fe2c0e9U, 0x012edc9eU, 0x3fe2d2b4U, 0x36e40268U, 0x3fe2e474U, 0x99509546U, 0x3fe2f62aU,
    0x334f10beU, 0x3fe307d7U, 0x0fa7fe6aU, 0x3fe3197aU, 0x39121d71U, 0x3fe32b13U, 0xba328995U, 0x3fe33ca2U,
    0x9d9ce1d3U, 0x3fe34e28U, 0xedd36ea0U, 0x3fe35fa4U, 0xb54747b6U, 0x3fe37117U, 0xfe58797fU, 0x3fe38280U,
    0xd3562a1aU, 0x3fe393e0U, 0x3e7ebdfaU, 0x3fe3a537U, 0x49fffc23U, 0x3fe3b684U, 0xfff73206U, 0x3fe3c7c7U,
    0x6a7156fbU, 0x3fe3d902U, 0x936b2f5cU, 0x3fe3ea33U, 0x84d16f42U, 0x3fe3fb5bU, 0x4880dce9U, 0x3fe40c7aU,
    0xe84672aeU, 0x3fe41d8fU, 0x6ddf80bfU, 0x3fe42e9cU, 0xe2f9ce67U, 0x3fe43f9fU, 0x5133bb0aU, 0x3fe4509aU,
    0xc21c5ec2U, 0x3fe4618bU, 0x3f33aaadU, 0x3fe47274U, 0xd1ea88dfU, 0x3fe48353U, 0x83a2fc07U, 0x3fe4942aU,
    0x5db03ebbU, 0x3fe4a4f8U, 0x6956e274U, 0x3fe4b5bdU, 0xafccee3aU, 0x3fe4c679U, 0x3a39fd00U, 0x3fe4d72dU,
    0x11b75bb1U, 0x3fe4e7d8U, 0x3f5026e9U, 0x3fe4f87aU, 0xcc01686bU, 0x3fe50913U, 0xc0ba3446U, 0x3fe519a4U,
    0x265bc5abU, 0x3fe52a2dU, 0x05b99b7dU, 0x3fe53aadU, 0x67999498U, 0x3fe54b24U, 0x54b40bcdU, 0x3fe55b93U,
    0xd5b3f399U, 0x3fe56bf9U, 0xf336f191U, 0x3fe57c57U, 0xb5cd7989U, 0x3fe58cadU, 0x25fae87eU, 0x3fe59cfbU,
    0x4c359f2dU, 0x3fe5ad40U, 0x30e71c73U, 0x3fe5bd7dU, 0xdc6c1765U, 0x3fe5cdb1U, 0x57149923U, 0x3fe5dddeU,
    0xa9241675U, 0x3fe5ee02U, 0xdad18919U, 0x3fe5fe1eU, 0xf44788d9U, 0x3fe60e32U, 0xfda46467U, 0x3fe61e3eU,
    0xfefa39efU, 0x3fe62e42U};

// Original 727FE0 exponential grid, shared by the two distinct native tails.
constexpr std::uint32_t kExponentialWords[] = {
    0x00000000U, 0x3ff00000U, 0x3e778061U, 0x3ff02c9aU, 0xd3158574U, 0x3ff059b0U, 0x18759bc8U, 0x3ff08745U,
    0x6cf9890fU, 0x3ff0b558U, 0x32d3d1a2U, 0x3ff0e3ecU, 0xd0125b51U, 0x3ff11301U, 0xaea92de0U, 0x3ff1429aU,
    0x3c7d517bU, 0x3ff172b8U, 0xeb6fcb75U, 0x3ff1a35bU, 0x3168b9aaU, 0x3ff1d487U, 0x88628cd6U, 0x3ff2063bU,
    0x6e756238U, 0x3ff2387aU, 0x65e27cddU, 0x3ff26b45U, 0xf51fdee1U, 0x3ff29e9dU, 0xa6e4030bU, 0x3ff2d285U,
    0x0a31b715U, 0x3ff306feU, 0xb26416ffU, 0x3ff33c08U, 0x373aa9cbU, 0x3ff371a7U, 0x34e59ff7U, 0x3ff3a7dbU,
    0x4c123422U, 0x3ff3dea6U, 0x21f72e2aU, 0x3ff4160aU, 0x6061892dU, 0x3ff44e08U, 0xb5c13cd0U, 0x3ff486a2U,
    0xd5362a27U, 0x3ff4bfdaU, 0x769d2ca7U, 0x3ff4f9b2U, 0x569d4f82U, 0x3ff5342bU, 0x36b527daU, 0x3ff56f47U,
    0xdd485429U, 0x3ff5ab07U, 0x15ad2148U, 0x3ff5e76fU, 0xb03a5585U, 0x3ff6247eU, 0x82552225U, 0x3ff66238U,
    0x667f3bcdU, 0x3ff6a09eU, 0x3c651a2fU, 0x3ff6dfb2U, 0xe8ec5f74U, 0x3ff71f75U, 0x564267c9U, 0x3ff75febU,
    0x73eb0187U, 0x3ff7a114U, 0x36cf4e62U, 0x3ff7e2f3U, 0x994cce13U, 0x3ff82589U, 0x9b4492edU, 0x3ff868d9U,
    0x422aa0dbU, 0x3ff8ace5U, 0x99157736U, 0x3ff8f1aeU, 0xb0cdc5e5U, 0x3ff93737U, 0x9fde4e50U, 0x3ff97d82U,
    0x82a3f090U, 0x3ff9c491U, 0x7b5de565U, 0x3ffa0c66U, 0xb23e255dU, 0x3ffa5503U, 0x5579fdbfU, 0x3ffa9e6bU,
    0x995ad3adU, 0x3ffae89fU, 0xb84f15fbU, 0x3ffb33a2U, 0xf2fb5e47U, 0x3ffb7f76U, 0x904bc1d2U, 0x3ffbcc1eU,
    0xdd85529cU, 0x3ffc199bU, 0x2e57d14bU, 0x3ffc67f1U, 0xdcef9069U, 0x3ffcb720U, 0x4a07897cU, 0x3ffd072dU,
    0xdcfba487U, 0x3ffd5818U, 0x03db3285U, 0x3ffda9e6U, 0x337b9b5fU, 0x3ffdfc97U, 0xe78b3ff6U, 0x3ffe502eU,
    0xa2a490daU, 0x3ffea4afU, 0xee615a27U, 0x3ffefa1bU, 0x5b6e4540U, 0x3fff5076U, 0x819e90d8U, 0x3fffa7c1U};

static_assert(sizeof(kPowerReciprocalWords) / sizeof(kPowerReciprocalWords[0]) == 514);
static_assert(sizeof(kPowerLogWords) / sizeof(kPowerLogWords[0]) == 514);
static_assert(sizeof(kExponentialWords) / sizeof(kExponentialWords[0]) == 128);

double doubleFromBits(std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t floatBits(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

#if 0  // Retained SSE2 packed binary64 implementations.
__m128d scalar(std::uint64_t bits) noexcept
{
    return _mm_set_sd(doubleFromBits(bits));
}

__m128d pair(std::uint64_t low, std::uint64_t high) noexcept
{
    return _mm_set_pd(doubleFromBits(high), doubleFromBits(low));
}

__m128d tableValue(const std::uint32_t* words, std::uint32_t index) noexcept
{
    const std::uint64_t bits = words[index * 2] |
        (static_cast<std::uint64_t>(words[index * 2 + 1]) << 32);
    return scalar(bits);
}

__m128d repeatHigh(__m128d value) noexcept
{
    return _mm_castsi128_pd(_mm_shuffle_epi32(_mm_castpd_si128(value), 0xee));
}

}  // namespace

float EvaluatePamFloatPowerSelectorZero(float base, float exponent) noexcept
{
    const std::uint32_t exponentBits = floatBits(exponent);
    // The finite native identities precede the packed input conversion.
    if ((exponentBits & 0x7fffffffU) == 0)
        return 1.0f;
    if (exponentBits == 0x3f800000U)
        return base;

    const __m128d inputs = _mm_cvtps_pd(
        _mm_unpacklo_ps(_mm_set_ss(exponent), _mm_set_ss(base)));
    __m128d logarithm = _mm_setzero_pd();
    bool nearOne = false;
    if (floatBits(base) < 0x3f880000U) {
        const __m128d delta = _mm_sub_sd(repeatHigh(inputs), scalar(0x3ff0000000000000ULL));
        const std::uint64_t magnitude =
            static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm_castpd_si128(delta))) &
            0x7fffffffffffffffULL;
        nearOne = magnitude < 0x3fb0000000000000ULL;
        if (nearOne) {
            const __m128d denominator = _mm_add_sd(delta, scalar(0x4000000000000000ULL));
            const __m128d quotient = _mm_div_sd(delta, denominator);
            const __m128d product = _mm_mul_sd(quotient, delta);
            const __m128d doubled = _mm_add_sd(quotient, quotient);
            const __m128d squared = _mm_mul_sd(doubled, doubled);
            const __m128d repeatedSquared =
                _mm_castsi128_pd(_mm_shuffle_epi32(_mm_castpd_si128(squared), 0x44));
            __m128d coefficients = _mm_mul_pd(repeatedSquared,
                pair(0x3f89999999bac6d4ULL, 0x3f3c8034c85dfff0ULL));
            const __m128d cubed = _mm_mul_sd(doubled, squared);
            coefficients = _mm_add_pd(coefficients,
                pair(0x3fb55555555554e6ULL, 0x3f62492307f1519fULL));
            const __m128d fourth = _mm_mul_sd(squared, squared);
            const __m128d seventh = _mm_mul_sd(fourth, cubed);
            const __m128d terms = _mm_mul_pd(_mm_unpacklo_pd(cubed, seventh), coefficients);
            __m128d correction = _mm_add_sd(terms, repeatHigh(terms));
            correction = _mm_sub_sd(correction, product);
            logarithm = _mm_add_sd(delta, correction);
        }
    }
    if (!nearOne) {
        // 7231E0 is asymmetric. Its high lane retains the ORIGINAL exponent;
        // extracting the exponent from the normalized low lane loses it.
        __m128d normalized = _mm_and_pd(repeatHigh(inputs),
            pair(0x000fffffffffffffULL, 0x7ff0000000000000ULL));
        const std::uint64_t mantissa =
            static_cast<std::uint64_t>(_mm_cvtsi128_si64(_mm_castpd_si128(normalized)));
        // Original SHR by 44 then ADC includes the discarded bit 43.
        const std::uint32_t index = static_cast<std::uint32_t>(
            (mantissa >> 44) + ((mantissa >> 43) & 1));
        const __m128d rounded = scalar((static_cast<std::uint64_t>(index) | 0x3fe00ULL) << 44);
        normalized = _mm_or_pd(normalized, scalar(0x3fe0000000000000ULL));
        const __m128i originalExponent = _mm_sub_epi64(
            _mm_srli_epi64(_mm_castpd_si128(repeatHigh(normalized)), 52),
            _mm_set_epi64x(0, 0x3ff));
        __m128d exponentValue = _mm_cvtepi32_pd(originalExponent);
        __m128d delta = _mm_sub_sd(rounded, normalized);
        delta = _mm_mul_sd(delta, tableValue(kPowerReciprocalWords, index));
        __m128d coefficient = _mm_mul_sd(scalar(0x3fd5555555555555ULL), delta);
        const __m128d squared = _mm_mul_sd(delta, delta);
        coefficient = _mm_add_sd(coefficient, scalar(0x3fe0000000000000ULL));
        __m128d correction = _mm_mul_sd(squared, coefficient);
        correction = _mm_add_sd(correction, delta);
        exponentValue = _mm_mul_sd(exponentValue, scalar(0x3fe62e42fefa39efULL));
        exponentValue = _mm_add_sd(exponentValue, tableValue(kPowerLogWords, index));
        logarithm = _mm_sub_sd(exponentValue, correction);
    }

    // The declared domain excludes the original 723134/13C error branches:
    // z must be above double bits C059D1DA00000000 and at most 40562E4300000000,
    // and the reconstructed float result must be finite. No CRT is substituted.
    __m128d value = _mm_mul_sd(inputs, logarithm);
    const __m128d scaled = _mm_mul_pd(value, pair(0x40571547652b82feULL, 0));
    __m128i integers = _mm_cvtpd_epi32(scaled);  // current MXCSR, not truncation
    __m128d rounded = _mm_cvtepi32_pd(integers);
    rounded = _mm_mul_sd(rounded, scalar(0x3f862e42fefa39efULL));
    value = _mm_sub_sd(value, rounded);
    const __m128d residual = value;
    __m128d coefficient = _mm_mul_sd(scalar(0x3fc5555555555555ULL), value);
    value = _mm_mul_sd(value, residual);
    coefficient = _mm_add_sd(coefficient, scalar(0x3fe0000000000000ULL));
    value = _mm_mul_sd(value, coefficient);
    value = _mm_add_sd(value, residual);
    const std::uint32_t index =
        static_cast<std::uint32_t>(_mm_cvtsi128_si32(integers)) & 0x3fU;
    const __m128d exponential = tableValue(kExponentialWords, index);
    value = _mm_mul_sd(value, exponential);
    value = _mm_add_sd(value, exponential);
    // This pow tail adds exponent BITS to the polynomial/table double. It is
    // not a float call to the exp function and does not multiply a new scale.
    integers = _mm_srai_epi32(integers, 6);
    integers = _mm_slli_epi64(integers, 52);
    const __m128i result = _mm_add_epi64(integers, _mm_castpd_si128(value));
    return _mm_cvtss_f32(_mm_cvtsd_ss(_mm_castpd_ps(value), _mm_castsi128_pd(result)));
}

float EvaluatePamNormalExpSelectorZero(float input) noexcept
{
    // Same actual normal 6038A0 path already recovered in the bitstream owner.
    // The float input is converted once; this differs from pow's double tail.
    const __m128d x = _mm_cvtss_sd(_mm_setzero_pd(), _mm_set_ss(input));
    const __m128d scaled = _mm_mul_sd(scalar(0x40571547652b82feULL), x);
    const std::int32_t n = _mm_cvtsi128_si32(_mm_cvtpd_epi32(scaled));
    const __m128d rounded = _mm_cvtsi32_sd(_mm_setzero_pd(), n);
    const __m128d residual = _mm_sub_sd(
        x, _mm_mul_sd(scalar(0x3f862e42fefa39efULL), rounded));
    const __m128d linear = _mm_add_sd(
        _mm_mul_sd(scalar(0x3fc5555555555555ULL), residual),
        scalar(0x3fe0000000000000ULL));
    const __m128d polynomial = _mm_add_sd(
        _mm_mul_sd(_mm_mul_sd(residual, residual), linear), residual);
    const std::uint32_t index = static_cast<std::uint32_t>(n) & 0x3fU;
    const __m128d exponential = tableValue(kExponentialWords, index);
    const __m128d unscaled = _mm_add_sd(_mm_mul_sd(polynomial, exponential), exponential);
    const std::int32_t exponent = (n - static_cast<std::int32_t>(index)) / 64 + 0x3ff;
    const __m128d scale = scalar(static_cast<std::uint64_t>(exponent) << 52);
    return _mm_cvtss_f32(_mm_cvtsd_ss(_mm_setzero_ps(), _mm_mul_sd(unscaled, scale)));
}

float EvaluatePamNonnegativeSqrtSelectorZero(float input) noexcept
{
    return _mm_cvtss_f32(_mm_sqrt_ss(_mm_set_ss(input)));
}
#endif

}  // namespace

namespace {

double tableValueScalar(const std::uint32_t* words, std::uint32_t index) noexcept
{
    const std::uint64_t bits = words[index * 2] |
        (static_cast<std::uint64_t>(words[index * 2 + 1]) << 32);
    return doubleFromBits(bits);
}

std::int32_t roundDoubleToInt32Current(const double value) noexcept
{
    const double rounded = std::nearbyint(value);
    if (!std::isfinite(rounded) || rounded < -2147483648.0 ||
        rounded > 2147483647.0)
        return std::numeric_limits<std::int32_t>::min();
    return static_cast<std::int32_t>(rounded);
}

std::int32_t arithmeticShiftRightSix(const std::int32_t value) noexcept
{
    return value >= 0 ? value / 64 : -1 - ((-1 - value) / 64);
}

std::uint64_t bitsFromDouble(const double value) noexcept
{
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

}  // namespace

float EvaluatePamFloatPowerSelectorZero(float base, float exponent) noexcept
{
    const std::uint32_t exponentBits = floatBits(exponent);
    if ((exponentBits & 0x7fffffffU) == 0)
        return 1.0f;
    if (exponentBits == 0x3f800000U)
        return base;

    const double exponent64 = static_cast<double>(exponent);
    const double base64 = static_cast<double>(base);
    double logarithm = 0.0;
    bool nearOne = false;
    if (floatBits(base) < 0x3f880000U) {
        const double delta = detail::SubtractFloat64(
            base64, doubleFromBits(0x3ff0000000000000ULL));
        const std::uint64_t magnitude = bitsFromDouble(delta) &
            0x7fffffffffffffffULL;
        nearOne = magnitude < 0x3fb0000000000000ULL;
        if (nearOne) {
            const double denominator = detail::AddFloat64(
                delta, doubleFromBits(0x4000000000000000ULL));
            const double quotient = detail::DivideFloat64(delta, denominator);
            const double product = detail::MultiplyFloat64(quotient, delta);
            const double doubled = detail::AddFloat64(quotient, quotient);
            const double squared = detail::MultiplyFloat64(doubled, doubled);
            double coefficient0 = detail::MultiplyFloat64(
                squared, doubleFromBits(0x3f89999999bac6d4ULL));
            double coefficient1 = detail::MultiplyFloat64(
                squared, doubleFromBits(0x3f3c8034c85dfff0ULL));
            const double cubed = detail::MultiplyFloat64(doubled, squared);
            coefficient0 = detail::AddFloat64(
                coefficient0, doubleFromBits(0x3fb55555555554e6ULL));
            coefficient1 = detail::AddFloat64(
                coefficient1, doubleFromBits(0x3f62492307f1519fULL));
            const double fourth = detail::MultiplyFloat64(squared, squared);
            const double seventh = detail::MultiplyFloat64(fourth, cubed);
            const double term0 = detail::MultiplyFloat64(cubed, coefficient0);
            const double term1 = detail::MultiplyFloat64(seventh, coefficient1);
            double correction = detail::AddFloat64(term0, term1);
            correction = detail::SubtractFloat64(correction, product);
            logarithm = detail::AddFloat64(delta, correction);
        }
    }

    if (!nearOne) {
        const std::uint64_t baseBits = bitsFromDouble(base64);
        const std::uint64_t mantissa = baseBits & 0x000fffffffffffffULL;
        const std::uint32_t index = static_cast<std::uint32_t>(
            (mantissa >> 44) + ((mantissa >> 43) & 1));
        const std::uint64_t roundedBits =
            (static_cast<std::uint64_t>(index) | 0x3fe00ULL) << 44;
        const double rounded = doubleFromBits(roundedBits);
        const double normalized = doubleFromBits(
            mantissa | 0x3fe0000000000000ULL);
        const std::int32_t originalExponent = static_cast<std::int32_t>(
            (baseBits >> 52) & 0x7ffu) - 0x3ff;
        double delta = detail::SubtractFloat64(rounded, normalized);
        delta = detail::MultiplyFloat64(
            delta, tableValueScalar(kPowerReciprocalWords, index));
        double coefficient = detail::MultiplyFloat64(
            doubleFromBits(0x3fd5555555555555ULL), delta);
        const double squared = detail::MultiplyFloat64(delta, delta);
        coefficient = detail::AddFloat64(
            coefficient, doubleFromBits(0x3fe0000000000000ULL));
        double correction = detail::MultiplyFloat64(squared, coefficient);
        correction = detail::AddFloat64(correction, delta);
        double exponentValue = detail::MultiplyFloat64(
            static_cast<double>(originalExponent),
            doubleFromBits(0x3fe62e42fefa39efULL));
        exponentValue = detail::AddFloat64(
            exponentValue, tableValueScalar(kPowerLogWords, index));
        logarithm = detail::SubtractFloat64(exponentValue, correction);
    }

    // Original 723134 tail: nearest-even integer reduction, binary64 polynomial,
    // table multiply/add, then integer exponent bits are added to the result.
    double value = detail::MultiplyFloat64(exponent64, logarithm);
    const double scaled = detail::MultiplyFloat64(
        value, doubleFromBits(0x40571547652b82feULL));
    const std::int32_t integers = roundDoubleToInt32Current(scaled);
    double rounded = detail::MultiplyFloat64(
        static_cast<double>(integers), doubleFromBits(0x3f862e42fefa39efULL));
    value = detail::SubtractFloat64(value, rounded);
    const double residual = value;
    double coefficient = detail::MultiplyFloat64(
        doubleFromBits(0x3fc5555555555555ULL), value);
    value = detail::MultiplyFloat64(value, residual);
    coefficient = detail::AddFloat64(
        coefficient, doubleFromBits(0x3fe0000000000000ULL));
    value = detail::MultiplyFloat64(value, coefficient);
    value = detail::AddFloat64(value, residual);
    const std::uint32_t index = static_cast<std::uint32_t>(integers) & 0x3fU;
    const double exponential = tableValueScalar(kExponentialWords, index);
    value = detail::MultiplyFloat64(value, exponential);
    value = detail::AddFloat64(value, exponential);
    const std::int32_t exponentAdjustment = arithmeticShiftRightSix(integers);
    const std::uint64_t exponentAdjustmentBits =
        static_cast<std::uint64_t>(static_cast<std::uint32_t>(exponentAdjustment)) << 52;
    const double result = doubleFromBits(bitsFromDouble(value) + exponentAdjustmentBits);
    return static_cast<float>(result);
}

float EvaluatePamNormalExpSelectorZero(float input) noexcept
{
    const double x = static_cast<double>(input);
    const double scaled = detail::MultiplyFloat64(
        doubleFromBits(0x40571547652b82feULL), x);
    const std::int32_t n = roundDoubleToInt32Current(scaled);
    const double rounded = static_cast<double>(n);
    const double residual = detail::SubtractFloat64(
        x, detail::MultiplyFloat64(
            doubleFromBits(0x3f862e42fefa39efULL), rounded));
    const double linear = detail::AddFloat64(
        detail::MultiplyFloat64(
            doubleFromBits(0x3fc5555555555555ULL), residual),
        doubleFromBits(0x3fe0000000000000ULL));
    const double polynomial = detail::AddFloat64(
        detail::MultiplyFloat64(
            detail::MultiplyFloat64(residual, residual), linear), residual);
    const std::uint32_t index = static_cast<std::uint32_t>(n) & 0x3fU;
    const double exponential = tableValueScalar(kExponentialWords, index);
    const double unscaled = detail::AddFloat64(
        detail::MultiplyFloat64(polynomial, exponential), exponential);
    const std::int32_t exponent = (n - static_cast<std::int32_t>(index)) / 64 + 0x3ff;
    const double scale = doubleFromBits(
        static_cast<std::uint64_t>(exponent) << 52);
    return static_cast<float>(detail::MultiplyFloat64(unscaled, scale));
}

float EvaluatePamNonnegativeSqrtSelectorZero(float input) noexcept
{
    return detail::SquareRootFloat32(input);
}

}  // namespace catb::aac::recovered
