#pragma once
#define HD_NDIM 1
#ifndef HD_NCOMP
#define HD_NCOMP 0 // Override for the Saha composition run; legacy runs remain available.
#endif
#define HD_NUSER 0
// Case-specific audited initial remap, before depositing the thermal bomb.
#ifndef HD_CCSN_MERGE_THIN_SHELLS
#define HD_CCSN_MERGE_THIN_SHELLS 0
#endif
