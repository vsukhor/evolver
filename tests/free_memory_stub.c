/* Replaces the C library's sysinfo(), so that a test can make Evolver believe that
   little memory is free: EVTEST_FREERAM is the number of bytes. */
#include <stdlib.h>
#include <sys/syscall.h>
#include <sys/sysinfo.h>
#include <unistd.h>

int sysinfo(struct sysinfo *info)
{ const char *bytes = getenv("EVTEST_FREERAM");
  int retval = (int)syscall(SYS_sysinfo, info);

  if ( bytes && retval == 0 )
  { info->freeram = strtoul(bytes, NULL, 10);
    info->mem_unit = 1;
  }
  return retval;
}
