#ifndef GBARS_H
#define GBARS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct GbarsArchive GbarsArchive;

typedef struct GbarsBuffer {
    uint8_t *data;
    size_t len;
} GbarsBuffer;

const char *gbars_version(void);
const char *gbars_last_error(void);

GbarsArchive *gbars_archive_open(const char *path);
GbarsArchive *gbars_archive_from_bytes(const uint8_t *data, size_t len);
void gbars_archive_close(GbarsArchive *arch);

size_t gbars_archive_record_count(const GbarsArchive *arch);
size_t gbars_archive_file_count(const GbarsArchive *arch);
int gbars_archive_verify(const GbarsArchive *arch, size_t threads);

int gbars_archive_decompress_file(const GbarsArchive *arch, size_t file_id, GbarsBuffer *out_buf);
char *gbars_archive_fetch(
    const GbarsArchive *arch,
    const char *accession,
    uint64_t start,
    uint64_t end,
    const char *format
);
char *gbars_archive_info_json(const GbarsArchive *arch);

int gbars_compress_file(const char *src_path, const char *dst_path, int level);

void gbars_buffer_free(GbarsBuffer buf);
void gbars_string_free(char *s);

#ifdef __cplusplus
}
#endif

#endif /* GBARS_H */
