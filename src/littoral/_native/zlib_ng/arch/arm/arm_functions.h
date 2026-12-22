/* Modified for LITTORAL: 128-bit ARM SIMD variants omitted; ARMv8 CRC32 and generic C retained. */
/* arm_functions.h -- ARM implementations for arch-specific functions.
 * For conditions of distribution and use, see copyright notice in zlib.h
 */

#ifndef ARM_FUNCTIONS_H_
#define ARM_FUNCTIONS_H_


#ifdef ARM_CRC32
uint32_t crc32_armv8(uint32_t crc, const uint8_t *buf, size_t len);
void     crc32_fold_copy_armv8(crc32_fold *crc, uint8_t *dst, const uint8_t *src, size_t len);
void     crc32_fold_armv8(crc32_fold *crc, const uint8_t *src, size_t len, uint32_t init_crc);
#endif

#ifdef ARM_SIMD
void slide_hash_armv6(deflate_state *s);
#endif


#ifdef DISABLE_RUNTIME_CPU_DETECTION
// ARM - SIMD
#  if (defined(ARM_SIMD) && defined(__ARM_FEATURE_SIMD32)) || defined(ARM_NOCHECK_SIMD)
#    undef native_slide_hash
#    define native_slide_hash slide_hash_armv6
#  endif
// ARM - CRC32
#  if (defined(ARM_CRC32) && defined(__ARM_FEATURE_CRC32))
#    undef native_crc32
#    define native_crc32 crc32_armv8
#    undef native_crc32_fold
#    define native_crc32_fold crc32_fold_armv8
#    undef native_crc32_fold_copy
#    define native_crc32_fold_copy crc32_fold_copy_armv8
#  endif
#endif

#endif /* ARM_FUNCTIONS_H_ */
