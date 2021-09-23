#ifndef DBG_H_
#define DBG_H_

#define ENABLE_DBG
//#define ENABLE_DBGLN

#include <stdio.h>

#ifdef ENABLE_DBG
#define DBG(...) do { printf("*** %s %s() %d: ", __FILE__, __FUNCTION__, __LINE__); printf(__VA_ARGS__); fflush(stdout); } while(0)
#else
#define DBG(...) do { } while(0)
#endif

#ifdef ENABLE_DBGLN
#define DBGLN(...) do { printf("*** %s %s() %d: ", __FILE__, __FUNCTION__, __LINE__); printf(__VA_ARGS__); printf("%s","\n"); fflush(stdout); } while(0)
#else
#define DBGLN(...) do {} while(0)
#endif
#endif
