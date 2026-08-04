#include "../../../src/neogb/f4.h"
#include "../../../src/neogb/io.h"

/* Signed coefficients must survive input import unchanged, even when
 * their magnitude exceeds the field characteristic. */
static int test_signed_coefficients(void)
{
    const uint32_t primes[] = {101, 32003, 1073741827};
    static const int32_t lens[] = {2};
    static const int32_t exps[] = {1, 0, 0, 1};
    static const int32_t cfs[][2] = {
        {1, -102}, {1, -32004}, {1, -1073741828}
    };

    for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i) {
        int32_t bld = 0, *blen = NULL, *bexp = NULL;
        void *bcf = NULL;
        const int64_t nterms = export_f4(malloc, &bld, &blen, &bexp, &bcf,
                lens, exps, cfs[i], primes[i], 0, 0, 2, 1, 12,
                1, 0, 0, 2, 1, 0, 0);
        const int32_t *cf = bcf;
        const int ok = bld == 1 && nterms == 2 && blen[0] == 2
            && memcmp(bexp, exps, sizeof(exps)) == 0
            && cf[0] == 1 && cf[1] == (int32_t)primes[i] - 1;
        free(blen);
        free(bexp);
        free(bcf);
        if (!ok) {
            return 1;
        }
    }

    return 0;
}

int main(void)
{
    const int32_t lens[]    =   {2, 2};
    const int32_t cfs[]     =   {1, -1, 1, -1};
    uint32_t field_char     =   32003;
    int32_t mon_order       =   0;
    int32_t elim_block_len  =   1;
    int32_t nr_vars         =   2;
    int32_t nr_gens         =   2;
    int32_t nr_nf           =   1; /* must be <= nr_gens */
    int32_t ht_size         =   17;
    int32_t nr_threads      =   1;
    int32_t max_nr_pairs    =   0;
    int32_t reset_ht        =   2;
    int32_t la_option       =   47; /* incorrect: should be fixed to 2 */
    int32_t use_signatures  =   0;
    int32_t reduce_gb       =   -1; /* incorrect: should be fixed to 0 */
    int32_t truncate_lifting =  -1; /* incorrect: should be fixed to 0 */
    int32_t info_level      =   2;
    int *invalid_gens       =   NULL;

    int res = validate_input_data(&invalid_gens, cfs, lens,
            &field_char, &mon_order, &elim_block_len, &nr_vars,
            &nr_gens, &nr_nf, &ht_size, &nr_threads, &max_nr_pairs,
            &reset_ht, &la_option, &use_signatures, &reduce_gb,
            &truncate_lifting, &info_level);

    if (res == -1) return 1;
    if (res == 0) return 1;

    if (invalid_gens[0] != 0 || invalid_gens[1] != 0) return 1; 
    if (field_char != 32003) return 1;
    if (mon_order != 0) return 1;
    if (elim_block_len != 1) return 1;
    if (nr_vars!= 2) return 1;
    if (nr_gens != 2) return 1;
    if (nr_nf != 1) return 1;
    if (ht_size != 17) return 1;
    if (nr_threads != 1) return 1;
    if (max_nr_pairs != 0) return 1;
    if (reset_ht != 2) return 1;
    if (la_option != 2) return 1; /* fixed */
    if (use_signatures != 0) return 1;
    if (reduce_gb != 0) return 1; /* fixed */
    if (truncate_lifting != 0) return 1;
    if (info_level != 2) return 1;

    free(invalid_gens);
    return test_signed_coefficients();
}
