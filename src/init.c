#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* Registration of the .C entry points in diffIRT.c (generated with
   tools::package_native_routine_registration_skeleton, plus the test hook
   diffIRT_threads_used). Argument counts must match the .C calls in R/. */

/* .C calls */
extern void AQmoments(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void ddiffBase(void *, void *, void *, void *, void *, void *);
extern void DERdiff(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void DERdiffAn(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void DERdiffAQ(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void diffIRT_threads(void *, void *);
extern void diffIRT_threads_used(void *);
extern void FACscore(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void LLdiff(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void LLdiffAQ(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void LLfacA(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void LLfacV(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void LLpoints(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);
extern void mdiffQQ(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);

static const R_CMethodDef CEntries[] = {
    {"AQmoments",       (DL_FUNC) &AQmoments,       20},
    {"ddiffBase",       (DL_FUNC) &ddiffBase,        6},
    {"DERdiff",         (DL_FUNC) &DERdiff,         20},
    {"DERdiffAn",       (DL_FUNC) &DERdiffAn,       20},
    {"DERdiffAQ",       (DL_FUNC) &DERdiffAQ,       23},
    {"diffIRT_threads", (DL_FUNC) &diffIRT_threads,  2},
    {"diffIRT_threads_used", (DL_FUNC) &diffIRT_threads_used, 1},
    {"FACscore",        (DL_FUNC) &FACscore,        24},
    {"LLdiff",          (DL_FUNC) &LLdiff,          16},
    {"LLdiffAQ",        (DL_FUNC) &LLdiffAQ,        20},
    {"LLfacA",          (DL_FUNC) &LLfacA,          17},
    {"LLfacV",          (DL_FUNC) &LLfacV,          17},
    {"LLpoints",        (DL_FUNC) &LLpoints,        13},
    {"mdiffQQ",         (DL_FUNC) &mdiffQQ,         13},
    {NULL, NULL, 0}
};

void R_init_diffIRT(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
