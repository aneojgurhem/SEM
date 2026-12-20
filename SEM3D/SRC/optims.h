#ifndef OPTIMS_H
#define OPTIMS_H

#if defined(OPENMP)

#define OMPACC_ATOMIC_OP(value)          !$omp atomic value
#define OMPACC_DECL_ROUTINE_WORKER       !$omp declare target

#define OMPACC_ENTER_DATA                !$omp target enter data
#define OMPACC_EXIT_DATA                 !$omp target exit data

#define OMPACC_COPYIN(x)                 !$omp& map(to:x)
#define OMPACC_PRESENT(x)                !$omp& map(present,alloc:x)
#define OMPACC_DELETE(x)                 !$omp& map(delete:x)
#define OMPACC_CREATE(x)                 !$omp& map(alloc:x)

#elif defined(OPENACC)

#define OMPACC_ATOMIC_OP(value)          !$acc atomic value
#define OMPACC_DECL_ROUTINE_WORKER       !$acc routine worker

#define OMPACC_ENTER_DATA                !$acc enter data
#define OMPACC_EXIT_DATA                 !$acc exit data

#define OMPACC_COPYIN(x)                 !$acc& copyin(x)
#define OMPACC_PRESENT(x)                !$acc& present(x)
#define OMPACC_DELETE(x)                 !$acc& delete(x)
#define OMPACC_CREATE(x)                 !$acc& create(x)

#else

#define OMPACC_ATOMIC_OP(value)
#define OMPACC_DECL_ROUTINE_WORKER

#define OMPACC_ENTER_DATA
#define OMPACC_EXIT_DATA

#define OMPACC_COPYIN(x)
#define OMPACC_PRESENT(x)
#define OMPACC_DELETE(x)
#define OMPACC_CREATE(x)

#endif

#endif /* OPTIMS_H */