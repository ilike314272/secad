/* pg-mc: Monte Carlo engine for grid studies. Input and output are protobuf messages, see proto/study.proto. */
#ifndef PGMC_H
#define PGMC_H
#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(PGMC_BUILD_SHARED)
#define PGMC_API __declspec(dllexport)
#else
#define PGMC_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum { PGMC_OK = 0, PGMC_INVALID = 1, PGMC_CANCELLED = 2, PGMC_FAILED = 3 };

/* Run a serialized Study. On PGMC_OK, *out holds a serialized Result; otherwise a message in UTF-8.
 * Free it with pgmc_free. threads = 0 uses every core. Set *cancel (may be NULL) to nonzero from any thread
 * to stop early. Results do not depend on the number of threads or the instruction set, apart from the
 * fields that describe the run itself. */
PGMC_API int pgmc_run(const uint8_t *study, size_t size, int threads, const volatile int32_t *cancel, uint8_t **out, size_t *out_size);
PGMC_API void pgmc_free(uint8_t *p);

/* Decode and encode a Study; for checking the codec. */
PGMC_API int pgmc_echo(const uint8_t *study, size_t size, uint8_t **out, size_t *out_size);

#ifdef __cplusplus
}
#endif
#endif
