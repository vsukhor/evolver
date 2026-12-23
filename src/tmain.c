
/*************************************************************
*  This file is part of the Surface Evolver source code.     *
*  Programmer:  Ken Brakke, brakke@susqu.edu                 *
*************************************************************/

int crit_count; /* debugging */

/**********************************************************
*
*  File: tmain.c
*
*  Contents:  main() for Surface Evolver
*/

#if defined(WIN32) && !defined(WINVER)
#define _WIN32_WINNT 0x0500
#define _WIN32_WINDOWS 0x0410
#define WINVER 0x0400
#endif
#include "include.h"

#ifdef WIN32
#include <psapi.h>
#endif

int just_lex_flag = 0;  /* for -l option */

int cpu_affinity_flag = 0 ;  /* for -A option, fix thread affinities */

/***********************************************************************/
/* System-specific thread stuff is all in this file.                   */

#ifdef WINTHREADS
/* MS Windows multithreading */
DWORD WINAPI winthread_worker( void * arg );
CRITICAL_SECTION thread_cs;  /* main thread critical section */
CRITICAL_SECTION element_cs;  /* per element critical section */
CRITICAL_SECTION web_cs;  /* web structure critical section */
LPCRITICAL_SECTION element_mutex_ptr = &element_cs; /* for use in other files */
LPCRITICAL_SECTION web_mutex_ptr = &web_cs; /* for use in other files */
HANDLE workthread_wakeup; /* worker thread wake-up event */
HANDLE mainthread_wakeup; /* resume main thread event */
HANDLE barrier_event;  /* for synchronizing worker threads */
volatile LONG barrier_count;
HANDLE *threadlist;   /* thread handles */
DWORD thread_data_key;
#endif
#ifdef PTHREADS
/* portable Unix multithreading */
#include <semaphore.h>
/*#include <asm/msr.h> */
pthread_mutex_t thread_mutex;  /* main thread critical section */
pthread_mutex_t element_mutex;  /* element modify critical section */
pthread_mutex_t web_mutex;  /* web modify critical section */
static int launch_count; /* tasks launched, so workers know of new one */
void *element_mutex_ptr = (void*)&element_mutex; /* for use in other files */
void *web_mutex_ptr = (void*)&web_mutex; /* for use in other files */
pthread_cond_t workthread_wakeup; /* worker thread wake-up event */
pthread_cond_t mainthread_wakeup; /* resume main thread event */
pthread_t *threadlist;   /* thread ids */
void * pthread_worker ( void *);
pthread_key_t thread_data_key;
int task_serial_number; /* global */
#endif

int spincount = 0;  /* times to try spinlock before sleeping */

/* End of thread stuff.                                                */
/***********************************************************************/

char cmdstring[10000]; // for -r option
int cmdstring_flag; // for -r option

/* Separate thread for periodically printing state; useful when deadlocked */
int web_locks;
int thread_locks;
int element_locks;
int web_unlocks;
int thread_unlocks;
int element_unlocks;

int tty_flag;  /* to do tty interface instead of menus */

#if  defined(MOTIF) || defined(MAC_APP) || defined(WIN32S) || defined(MAC_CW)
#define main old_main
#endif

#ifdef SHARED_MEMORY
void m_set_idlist(void)
{ proc_ids[GET_THREAD_ID] = getpid(); }
#endif

#if defined(MPI_EVOLVER)
#define main old_main 
#endif

/********************************************************************
*
* function: push_command_file()
*
* purpose: Start reading the command file named on the command line.
*          An error traps back to here, to skip the file.
*/
static void push_command_file(char *cmdfilename)
{
  if ( !setjmp(jumpbuf[subshell_depth]) )
    push_commandfd(NULL,cmdfilename);
} // end push_command_file()

/********************************************************************
*
* function: main()
*
* purpose: program entry point
*/
int main(int argc,char *argv[]) 
{ int pause_flag=0;  /* whether to pause after banner message */
#ifndef __cplusplus
  static char *first_datafile;  /* static to survive longjmp */
#endif

  msgmax = 2000; 
  if ( !msg ) msg = my_list_calloc(1,msgmax,ETERNAL_BLOCK); 
  set_ctypes();

  outfd = stdout;
  erroutfd = stderr;
  sprintf(msg,"Surface Evolver %s, %d-bit\n",VERSION,8*(int)sizeof(int*));
  outstring(msg);
#ifdef LONG_ID
  if ( sizeof(int*) == 8 )
  { sprintf(msg,"Compiled with LONG_ID, for extraordinarily large models.\n",
      OFFSETMASK);
    outstring(msg);
  }
#endif

  // Calculate REAL precision
  /* find machine resolution */
  { REAL eps,one = 1.0;
    for ( eps = 1.0 ; one + eps != one ; eps /= 2.0 ) ;
    machine_eps = 2.0*eps;
    root8machine_eps = sqrt(sqrt(sqrt(machine_eps)));
    DPREC = floor(-log(machine_eps)/log(10.0));
    DWIDTH = DPREC + 3;
  }

#ifdef FLOAT128
  sprintf(msg,"Compiled for float128, %d digits precision.\n",DPREC);
  outstring(msg);
#elif defined(LONGDOUBLE)
  sprintf(msg,"Compiled for %d-byte long double, %d digits precision.\n",(int)sizeof(REAL),DPREC);
  outstring(msg);
#endif
  outstring("\n");

#ifdef MPI_EVOLVER
  MPI_Barrier(MPI_COMM_WORLD); /* wait for everybody to print */
#endif


 if ( sizeof(element_id) > sizeof(REAL) )
    kb_error(3102,"Bad datatype sizes: element_id is %d bytes, but REAL is %d.\n",
      UNRECOVERABLE);
      
#ifdef _HISTORY_H_
 /* readline history initialization */
 using_history(); 
#endif

#ifdef SGI_MULTI
  procs_requested = 1;  /* default at John's request.  m_get_numprocs(); */
#endif

#ifdef WIN32
/* Mutex for use between graph thread and main thread. */
/* Nameless to prevent interference between separate processes. */
  graphmutex = CreateMutex(NULL,0,NULL);
  mem_mutex = CreateMutex(NULL,0,NULL);
  transforms_mutex = CreateMutex(NULL,0,NULL);


#ifdef MPI_EVOLVER
  mpi_mutex = CreateMutex(NULL,0,NULL);
#endif
#elif defined(PTHREADS)
  pthread_mutex_init(&graphmutex,NULL);
  pthread_mutex_init(&transforms_mutex,NULL);
  pthread_mutex_init(&mem_mutex,NULL);
#ifdef MPI_EVOLVER
  pthread_mutex_init(&mpi_mutex,NULL);
#endif
#endif



  print_express(NULL,0); /* just to initialize string allocation */

  find_cpu_speed();
  
  /* parse command line options */
  if ( argc > 0 )
  {
     argv++; argc--;
     while (  argc && (argv[0] != NULL) && (argv[0][0] == '-') )
     { switch ( argv[0][1] )
     {    case 'U': 
#ifdef WIN32
          FreeConsole();
#endif
            break;
          case 'E': err_tok_gen_flag = 1;
                    break;
          case 'a': auto_convert_flag = (argv[0][2]=='-') ? 0 : 1; break;
          case 'q': option_q = (argv[0][2]=='-') ? 0 : 1; break; 
          case 'Q': quiet_load_flag = 1; break;
          case 'e': echo_flag = 1; break;
		  case 'Z': pause_flag = 1; break;  /* chance to attach debugger */
#ifdef MPI_EVOLVER
          case 'z': mpi_debug = 1; break;
#endif
          case 't': tty_flag = 1;
                break; 
          case 'u': tty_flag = 1; 
                break; 
          case 'f' : /* commands from file */
                 cmdfilename = argv[0]+2;
                 if ( cmdfilename[0] == 0 ) /* probably a space inserted */
                    { cmdfilename = *++argv; argc--; }
                 break;

          case 'r' : // -r command line option
                 if ( argv[0][2] )
                   kb_strncpy(cmdstring,argv[0]+2,sizeof(cmdstring));
                 else /* probably a space inserted */
                 { kb_strncpy(cmdstring,argv[1],sizeof(cmdstring));
                   ++argv; argc--; 
                 }
                 // convert escapes
                 { char *c;
                   for ( c = cmdstring ; *c ; c++ )
                   { if ( *c == '\\' )
                     { *c = ' ';
                       switch ( c[1] )
                       { case 't': c[1] = '\t'; break;
                         case 'n': c[1] = '\n'; break;
                       }
                     }
                   }
                 }
                 cmdstring_flag = 1;
                 break;

          case 'd' :  /* parser debug */
                 yydebug = 1;
                 break;
          case 'i' : match_id_flag = 1; sparse_ibase_flag = 1; break;
          case 'I' : sparse_ibase_flag = 1; break;
          case 's' : default_random_seed = atoi(argv[0]+2); 
                     break;
          case 'p' : 
                if ( argv[0][2] )
                  procs_requested = atoi(argv[0]+2);
                else 
                { procs_requested = atoi(argv[1]);
                  argv++; argc--;
                }
#if defined(SGI_MULTI) || defined (THREADS)
                if ( procs_requested < 1 )
                  { kb_error(1321, 
                      "-p with nonpositive number. Threads set to 1.\n",
                                    WARNING);
                     procs_requested = 1;
                  }
                if ( procs_requested > MAXPROCS )
                { sprintf(errmsg,
    "This Evolver only compiled for a maximum of %d threads.\n",MAXPROCS);
                   kb_error(2551,errmsg,WARNING);
                  sprintf(errmsg,
     "Threads set to %d. Recompile with -DMAXPROCS=%d if you want more.\n",
                    MAXPROCS,procs_requested);
                  erroutstring(errmsg);
                  procs_requested = MAXPROCS;
               }
                  
#ifdef THREADS
                threadflag = 1;
#endif
#else
                kb_error(1322,"-p option not effective.  This Evolver not compiled for multithreading.\n", WARNING);
#endif
                break; 
          case 'A' : cpu_affinity_flag = 1; break;
          case 'x' : exit_after_error = 1; break;
          case 'w' : exit_after_warning = exit_after_error = 1; break;
          case 'y' : break_after_warning = 1; break;
          case 'm' : memdebug = 1; break;
          case 'l' : just_lex_flag = 1; break;
          default:
                 sprintf(msg,"Illegal option: %s\n",argv[0]); outstring(msg);
                 /* fall through */
          case 'h' :
                 outstring("Legal options: \n"); 
                 outstring("  -ffilename          take commands from file\n"); 
                 outstring("  -i                     use id numbers as in datafile\n"); 
                 outstring("  -q                     convert to named quantities\n"); 
                 outstring("  -a                     auto convert to named quantities when needed\n"); 
                 outstring("  -x                     exit after error\n"); 
                 outstring("  -w                     exit after warning\n"); 
                 outstring("  -y                     break after warning\n"); 
                 outstring("  -d                     parser debugging on\n"); 
                 outstring("  -m                     memory debugging on\n"); 
#ifdef SGI_MULTI
                 outstring("  -pn                    use n processes \n"); 
#endif
#if defined(THREADS)
                 outstring("  -pn                    use n worker threads \n"); 
#endif
                 outstring("  -h                     print this help\n"); 
                 break;
            }
        argv++; argc--;
     }
  }

  if ( pause_flag )
  { 
    #ifdef MPI_EVOLVER
      MPI_Barrier(MPI_COMM_WORLD);   // to get all banners printed first
      if ( this_task == MASTER_TASK )  // only master gets input, but all tasks wait on master anyway.
         prompt("\nPausing due to -Z option. Hit ENTER to continue.\n",msg,sizeof(msg));
      MPI_Barrier(MPI_COMM_WORLD);
    #else
         prompt("Pausing due to -Z option. Hit ENTER to continue.\n",msg,sizeof(msg));
    #endif
  }

 
#ifdef SGI_MULTI
  sprintf(msg,"Using %d processes on %d processors.\n\n",
      procs_requested,m_get_numprocs()); 
  outstring(msg);
  m_set_procs(procs_requested);
  if ( m_get_numprocs() > 1 )
  { int n;
     /* set up list of locks available for critical sections */
     usconfig(CONF_INITSIZE,200*_MAXLOCKS);
     usconfig(CONF_ARENATYPE,US_SHAREDONLY);
     usconfig(CONF_INITUSERS,4+m_get_numprocs());
     lock_arena = usinit(lock_arena_name);
     if ( lock_arena == NULL ) { perror(lock_arena_name); exit(2); }
     for ( n = 0 ; n < _MAXLOCKS ; n++ )
     { locklist[n] = usnewlock(lock_arena);
        if ( locklist[n] == NULL )
        { fprintf(stderr,"lock allocation failure on lock %d.\n",n);
          perror("usnewlock");
          exit(2);
        }
     }
     m_fork(m_set_idlist);
     m_park_procs();
     mpflag = M_INACTIVE;
  }
#endif
  nprocs = procs_requested;

#ifdef WINTHREADS
  main_thread_id = GetCurrentThreadId();
  if ( cpu_affinity_flag )
  { SetThreadAffinityMask(GetCurrentThread(),1);
    outstring("Set affinity of main thread to cpu 0.\n");
  }
  else if ( procs_requested <= 1 )
    affinity_mongering();

  /* Set up worker threads for MS-Windows multiprocessor machines */
  thread_data_key = TlsAlloc();
  TlsSetValue(thread_data_key,(void*)&default_thread_data);  // for main thread
  if ( threadflag )
  { int i;
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    workthread_wakeup = CreateEvent(NULL,TRUE,FALSE,NULL);
    mainthread_wakeup = CreateEvent(NULL,TRUE,TRUE,NULL);
    barrier_event = CreateEvent(NULL,TRUE,TRUE,NULL);

#if _WIN32_WINNT >= 0x0500  
    { InitializeCriticalSectionAndSpinCount(&thread_cs,spincount); 
      InitializeCriticalSectionAndSpinCount(&element_cs,spincount); 
      InitializeCriticalSectionAndSpinCount(&web_cs,spincount); 
    }
#else
    { InitializeCriticalSection(&thread_cs); 
      InitializeCriticalSection(&element_cs); 
      InitializeCriticalSection(&web_cs); 
    }
#endif
    if ( cpu_affinity_flag )  
      SetThreadAffinityMask(GetCurrentThread(),1);

    threadlist = (HANDLE*)my_list_calloc(procs_requested,sizeof(HANDLE),
                       ETERNAL_BLOCK);
    thread_data_ptrs = (struct thread_data**)my_list_calloc(procs_requested,
                      sizeof(struct thread_data*),ETERNAL_BLOCK);
    busythreads = procs_requested;
    barrier_count = procs_requested;
    ResetEvent(barrier_event);
    for ( i = 0 ; i < procs_requested ; i++ )
    { DWORD tid;  /* dummy for thread id */
      thread_data_ptrs[i] = 
           (struct thread_data *)my_list_calloc(1,sizeof(struct thread_data),
                 ETERNAL_BLOCK);
      thread_data_ptrs[i]->worker_id = i;
      threadlist[i] = CreateThread(NULL,0,winthread_worker,
                         thread_data_ptrs[i],0,&tid);  
      if ( threadlist[i] == NULL )
      { FormatMessage( 
           FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS,
           NULL, GetLastError(),
           MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT), /* Default language */
           (LPTSTR) &errmsg, ERRMSGSIZE, NULL );
        erroutstring("Cannot create worker threads.\n");
        kb_error(2190,errmsg,UNRECOVERABLE);
      }
      if ( cpu_affinity_flag )
      { DWORD_PTR  proc_affinity_mask,system_affinity_mask;
        GetProcessAffinityMask(GetCurrentProcess(),&proc_affinity_mask,
            &system_affinity_mask);
        if ( proc_affinity_mask & (2<<i) )
        { SetThreadAffinityMask(threadlist[i],2<<i);
          sprintf(msg,"Set affinity of worker thread %d to cpu %d.\n",i+1,i);
          outstring(msg);
        }
        else
        { sprintf(errmsg,"Cannot set affinity of worker thread %d to cpu %d; \n  process affinity mask is 0x%llX.\n",
                  i+1,i+1,(unsigned long long)proc_affinity_mask);
          kb_error(1932,errmsg,WARNING);
        }
      }
    }
    WaitForSingleObject(mainthread_wakeup,INFINITE);
    sprintf(msg,"Created %d worker threads on %d processor machine.\n",
        procs_requested,(int)si.dwNumberOfProcessors);
    if ( si.dwNumberOfProcessors == 1 ) 
       spincount = 1;  /* spin worthless on 1 cpu */
    else spincount = 4000;
    outstring(msg);
  }
#endif

#ifdef PTHREADS
  main_thread_id = pthread_self();
  /* Set up worker threads for Unix multiprocessor machines with pthreads */
  pthread_key_create(&thread_data_key,NULL);
  pthread_setspecific(thread_data_key,(void*)&default_thread_data); // for main thread
  if ( threadflag )
  { int i;
    pthread_cond_init(&mainthread_wakeup,NULL);
    pthread_cond_init(&workthread_wakeup,NULL);

    pthread_mutex_init(&thread_mutex, NULL);
    pthread_mutex_init(&element_mutex, NULL);
    pthread_mutex_init(&web_mutex, NULL);
    threadlist = (pthread_t *)my_list_calloc(procs_requested,sizeof(pthread_t),
              ETERNAL_BLOCK);
    thread_data_ptrs = (struct thread_data**)my_list_calloc(procs_requested,
                      sizeof(struct thread_data *),ETERNAL_BLOCK);
    busythreads = procs_requested;  /* countdown barrier */
    pthread_mutex_lock(&thread_mutex); 
    for ( i = 0 ; i < procs_requested ; i++ )
    { int ret;  /* dummy for thread id */
      thread_data_ptrs[i] = (struct thread_data *)my_list_calloc(1,
                sizeof(struct thread_data),ETERNAL_BLOCK);
      thread_data_ptrs[i]->worker_id = i;
      ret = pthread_create(threadlist+i,NULL,pthread_worker,
               (void*)(thread_data_ptrs[i]));
      if ( ret != 0 )
      {
        kb_error(2191,"Cannot create worker threads.\n",UNRECOVERABLE);
      }
    }
    /* wait for workers to begin waiting; */
    while ( busythreads > 0 )
      pthread_cond_wait(&mainthread_wakeup,&thread_mutex);
    pthread_mutex_unlock(&thread_mutex);

    sprintf(msg,"Created %d worker threads.\n", procs_requested);
    outstring(msg);
  }
#endif

  /* If not doing multiple processes then have a thread data
     structure so we don't have to write different code
     for threading and nonthreading various places */
  if ( thread_data_ptrs == NULL )
  { thread_data_ptrs = &default_thread_data_ptr;
    thread_data_ptrs[0] = &default_thread_data;
    #ifdef WINTHREADS
    /* set per-thread data */
    TlsSetValue(thread_data_key,(void*)&default_thread_data);
    #endif
    #ifdef PTHREADS
    /* set per-thread data */
    pthread_setspecific(thread_data_key,(void*)&default_thread_data);
    #endif
  }


  signal(SIGINT,catcher);    /* to catch user interrupt */     
#ifdef SIGUSR1
  signal(SIGUSR1,catcher);    /* to catch user interrupt */     
#endif
#ifdef SIGALRM
  signal(SIGALRM,catcher);    /* to catch alarm clock */     
#endif
#ifdef SIGTERM
  signal(SIGTERM,catcher);    /* to catch user interrupt, dump and kill  */     
#endif
#ifdef SIGHUP
  signal(SIGHUP,catcher);    /* to catch user interrupt, dump and kill  */     
#endif
#ifdef SIGPIPE
  signal(SIGPIPE,catcher);    /* to catch broken pipe */     
#endif

  ENTER_GRAPH_MUTEX;
  scoeff_init();
  vcoeff_init();  
//  reset_web();  /* in case no datafile on command line */
//  init_view();
  LEAVE_GRAPH_MUTEX;

  if ( argc && argv &&  argv[0] && argv[1] )
     kb_error(1323,"Extra command line arguments ignored.\n",WARNING);

  /* command sources stack */
  push_commandfd(stdin,"stdin");

  subshell_depth = 0;
  if ( cmdfilename )
    push_command_file(cmdfilename);

#ifdef __cplusplus
  char *to_load = (argc > 0) ? argv[0] : NULL; 
  for ( ;; )
  {
    try
    {
      startup(to_load);
      datafile_flag = 0;
      /* use C++ exception mechanism instead of setjmp/longjmp */
      for (;;)
      {
        try
        { 
          exec_commands(NULL,"Enter command: "); /* command read/execute loop */
        }
        catch ( int k )
        { 
        }
      }
    }
    catch ( loadexcep k )  /* corresponds to loadjumpbuf */
    { /* LOAD command returns here */
      if ( list && (list != permlist)) 
      { myfree((char*)list); list = NULL; }/* plug memory leak */
      to_load = loadfilename[0] ? loadfilename : NULL;
    }
    catch ( int j )   /* corresponds to jumpbuf */
    { to_load = NULL;
    }
  }

#else
  first_datafile = (argc > 0) ? argv[0] : NULL;
  if ( setjmp(loadjumpbuf) )
  { /* LOAD command returns here */
    if ( list && (list != permlist)) 
    { myfree((char*)list); list = NULL; }/* plug memory leak */
#ifdef MPI_EVOLVER
    if ( this_task == MASTER_TASK )
       mpi_loadfile();
#endif
    mpi_initialization_flag = 1;
    startup(loadfilename);
    mpi_initialization_flag = 0;
  }
  else
  { if ( setjmp(jumpbuf[subshell_depth]) )    /* return here after datafile errors */
    { 
        startup(NULL);
    }
    else
    { if ( first_datafile ) 
	    startup(first_datafile);
      else
	  {
#ifdef MPI_EVOLVER
		  if ( this_task != MASTER_TASK )
		    return 0; /* let master task ask for datafile */  
#endif
		  startup(NULL);
       }

    }
  }
  datafile_flag = 0;
#endif

#ifdef MPI_EVOLVER
//  MPI_Barrier(MPI_COMM_WORLD);
  if ( this_task > 0 )
    return 0;   /* return to mpi main() */
  calc_energy();  /* initial energy */
#endif

  subshell_depth = 0;
#ifdef __cplusplus
#else
  /* return here after commandfile  errors */
  while ( setjmp(jumpbuf[subshell_depth]) != 0 );   
  exec_commands(NULL,"Enter command: ");  /* command read and execute loop */
#endif

  my_exit(0);

  return 0; /* success return code */
} // end main()

#ifdef __cplusplus
void loadstub()
{ struct loadexcep something;
  throw something;
}
#endif

#ifdef WINTHREADS
/********************************************************************
* Function: affinity_mongering()
*
* Purpose: Since Windows wants to run all programs of the same name
*          on the same CPU, this function looks for other processes
*          whose name starts with "ev" and tries to set affinity
*          to an unused CPU.
*/
void affinity_mongering(void)
{   char szProcessName[MAX_PATH];
    DWORD aProcesses[1024];
	DWORD this_process = GetCurrentProcessId();
	DWORD cbNeeded, cProcesses;
    unsigned int i;
	DWORD_PTR procmask = 0,sysmask = 0,cummask = 0, maskcopy = 0, mainmask = 0, graphmask = 0;
	unsigned int cpu_top;
	unsigned int prime;

	// Get the list of process identifiers.
    if ( !EnumProcesses( aProcesses, sizeof(aProcesses), &cbNeeded ) )
        return ;

    // Calculate how many process identifiers were returned.
    cProcesses = cbNeeded / sizeof(DWORD);

	for ( i = 0; i < cProcesses; i++ )
    { if( (aProcesses[i] != 0) && (aProcesses[i] != this_process) )
      { HANDLE hProcess = OpenProcess( PROCESS_QUERY_INFORMATION |
                                   PROCESS_VM_READ, FALSE, aProcesses[i] );
	    if (NULL != hProcess )
        { HMODULE hMod;
          DWORD cbNeeded;

          if ( EnumProcessModules( hProcess, &hMod, sizeof(hMod), &cbNeeded) )
          { GetModuleBaseName( hProcess, hMod, szProcessName, sizeof(szProcessName)/sizeof(TCHAR) );
		    if ( strncmp(szProcessName,"ev",2) == 0 )
			{ GetProcessAffinityMask(hProcess,&procmask,&sysmask);
			  cummask |= procmask;
			}
		  }
		}
   	  }
	}
	// Be sure to get sysmask, in case this first Evolver
	GetProcessAffinityMask(GetCurrentProcess(),&procmask,&sysmask);

	// get highest cpu number
	for ( cpu_top = 0, maskcopy = sysmask ; maskcopy ; maskcopy >>= 1 )
		cpu_top++;

	// Now pick an unused CPU, if there are any.  Complicated by the fact
	// there might be hyperthreading, and we would rather not assign two
	// processes to the same physical core.  Also, want to give affinity
	// to two CPUs so graphics thread can have one.  To take care of
	// both kinds of hyperthread numbering, we increment by a prime
	// not dividing cpu_top.
	prime = 3;
	if ( (cpu_top % prime) == 0 ) prime = 5;
	if ( (cpu_top % prime) == 0 ) prime = 7;

	for ( i = 0 ; i < cpu_top ; i++ )
	{ unsigned int spot = (i*prime) % cpu_top;
	  unsigned int mask = 1 << spot;
	  if ( !(cummask & mask) )
	  { if ( mainmask )
	       graphmask = mask;
	    else
		   mainmask = mask;
	  }
	  if ( graphmask )
		 break;
	}

    if ( !graphmask )
		// nothing free, so don't do anything
		return;

//	SetProcessAffinityMask(GetCurrentProcess(),mainmask+graphmask);
	SetThreadAffinityMask(GetCurrentThread(),mainmask);
	graphics_affinity_mask = graphmask; // for graphics thread to use when launched

}
#endif

/********************************************************************
*
*  function: my_exit()
* 
*  purpose: graceful exit from program
*/

void my_exit(int code)
{
  if ( OOGL_flag ) End_OOGL();

#ifdef SIGTERM
  signal(SIGTERM,SIG_DFL);
#endif

#ifdef SGI_MULTI
  if ( nprocs > 1)
     { m_rele_procs();
       m_kill_procs();  /* kill any parallel threads */
     }
#endif

#if defined(MPI_EVOLVER)
  mpi_my_exit();
#endif

#ifdef USE_READLINE /* CSL */
  save_readline_history();
#endif
  

  exit(code);
} // end my_exit()

/********************************************************************
*
*  function: exec_commands()
*
*  purpose: reads and executes commands from input.
*              pops command file stack whenever end of file.
*/

static char *command_line;  /* command being read; not needed once parsed */
static size_t command_line_size;

int exec_commands(
  FILE *basefd,  /* stop when get back to this input source */
  char *promptstring  /* prompt to use */
)
{ /* main event loop of program */
  while ( commandfd && (commandfd != basefd))
  {
    datafile_flag = 0;  /* in case of error bailout sometimes */
    if ( !subshell_depth )
    {
      temp_free_all(); /* stray memory blocks */
      free_discards(DISCARDS_ALL); /* from previous cycle */
    }
    if ( prompt_long(promptstring,&command_line,&command_line_size) == EOF ) 
      pop_commandfd();
    else 
      if ( old_menu(command_line) == END_COMMANDS )
         return END_COMMANDS;
  }
  return 0;
} // end exec_commands()

#ifdef MAC_OS_X
/********************************************************************
*
* function: mac_exec_commands()
*
* purpose: wrapper for exec_commands so Mac main thread (which is
*          the draw thread) can call with one argument.
*/
struct thread_data mac_exec_thread_data;
void *mac_exec_commands(FILE *arg)
{
  (void)arg;

#ifdef __cplusplus
  char *to_load = NULL;
  int flag; /* so doesn't prompt user for input file first time, if have */
  pthread_setspecific(thread_data_key,(void*)&mac_exec_thread_data);
  flag = !datafilename[0];
  for ( ;; )
  {
    if ( flag )
       startup(to_load);
    flag = 1;
    try
    {
      /* use C++ exception mechanism instead of setjmp/longjmp */
      for (;;)
      {
        try
        { 
          chdir(curdir);
          exec_commands(NULL,"Enter command: "); /* command read/execute loop */
        }
        catch ( int k )
        { 
        }
      }
    }
    catch ( loadexcep k )  /* corresponds to loadjmpbuf */
    { /* LOAD command returns here */
      if ( list && (list != permlist)) 
      { myfree((char*)list); list = NULL; }/* plug memory leak */
      to_load = loadfilename[0] ? loadfilename : NULL;
    }
    catch ( int j )   /* corresponds to jumpbuf */
    { to_load = NULL;
    }
  }

#else
  pthread_setspecific(thread_data_key,(void*)&mac_exec_thread_data);
  if ( setjmp(loadjumpbuf) )
  { /* LOAD command returns here */
    if ( list && (list != permlist)) 
    { myfree((char*)list); list = NULL; }/* plug memory leak */
    startup(loadfilename);

  }
  else
  { if ( setjmp(jumpbuf[subshell_depth]) )    /* return here after datafile errors */
    { 
       exec_commands(NULL,"Enter command: "); /* command read/execute loop */
       // startup(NULL);
    }
    else
    { if ( do_show_flag == 1 )
         do_show(); 
      chdir(curdir);   /* so command thread gets proper directory */
      exec_commands(NULL,"Enter command: "); /* command read/execute loop */
     //  startup(NULL);
    }
  }
  datafile_flag = 0;
#endif

#ifdef MPI_EVOLVER
  MPI_Barrier(MPI_COMM_WORLD);
  if ( this_task > 0 )
    return 0;   /* return to mpi main() */
  calc_energy();  /* initial energy */
#endif

#ifdef __cplusplus
#else
  while ( setjmp(jumpbuf[subshell_depth]) != 0 );    /* return here after commandfile  errors */
  exec_commands(NULL,"Enter command: ");  /* command read and execute loop */
#endif

  return NULL;
} // end mac_exec_commands()
#endif

/********************************************************************
*
*  function: exec_file()
*
*  purpose: reads and executes commands from a file.
*              to be used by read "filename" command.
*              can be used in the middle of executing a command.
*/

void exec_file(
  FILE *fd,  /* file, if already opened, like stdin */
  char *name /* file name, if not already opened */
)
{ int old_read_depth = read_depth;
  push_commandfd(fd,name);
  do  /* main event loop of program */
  {
    temp_free_all(); /* stray memory blocks */
    free_discards(DISCARDS_SOME); /* from previous cycle */
    if ( prompt_long("Enter command: ",&command_line,&command_line_size) == EOF ) 
      pop_commandfd();
    else 
      old_menu(command_line);
  }
  while ( read_depth > old_read_depth ); 
} // end exec_file()

/****************************************************************
*
* Function: startup()
*
* Purpose:  Start new datafile.
*
*****************************************************************/

void startup(char *file_name)  /* NULL if need to ask for name */
{
  char *name = file_name;
  char response[100];
  FILE *newfd = NULL;

  /* be sure graphics thread is ok before loading new file */
  ENTER_GRAPH_MUTEX;
  LEAVE_GRAPH_MUTEX;

  datafile_flag = 0;
  /* close leftover input files */
  for ( ; read_depth > (cmdfilename ? 2 : 1) ; read_depth-- ) 
      fclose(cmdfile_stack[read_depth-1].fd);

file_retry:
  if ( name == NULL )
  { char *c;
#ifdef MPI_EVOLVER
    if ( this_task != MASTER_TASK )
       return; /* wait for master to get new name */
#endif
    prompt("Enter new datafile name (none to continue, q to quit): ",
       response,sizeof(response));
    c = strchr(response,'\n');
    if ( c ) *c = 0;
    // strip quotes
    if ( response[0] == '"' )
    { for ( c = response+1 ; *c ; c++ )
      { if ( *c == '"' && c[-1] != '\\' )
        { c[-1] = 0;
          break;
        }
        c[-1] = *c;
      }
    }
    if ( (strcmp(response,"q") == 0) || (strcmp(response,"quit")==0)
           || (strcmp(response,"bye")==0) || (strcmp(response,"exit")==0))
             my_exit(0);
    else if ( !response[0] ) 
    { if ( datafilename[0] ) 
        return; /* continue same */
      else
        goto emptybailout;
    }
    name = response;
#ifdef MPI_EVOLVER
	strcpy(loadfilename,name);
	mpi_loadfile();
#endif
  }
  newfd = path_open(name,SETDATAFILENAME);
  if (newfd == NULL)
  { if ( name[0] )
    { 
	  sprintf(msg,"Cannot open datafile %.500s.\n",name);
      erroutstring(msg);
      if ( exit_after_error ) my_exit(1);
      name = NULL;
      while ( read_depth > (cmdfilename ? 2 : 1)  ) pop_commandfd(); 
      goto file_retry;
    }
    return; /* continue with old */
  }

#ifdef WIN32
#ifdef MPI_EVOLVER
  sprintf(console_title,"Surface Evolver MPI - %s",name);
#else
  sprintf(console_title,"Surface Evolver - %s",name);
#endif
  SetConsoleTitleA(console_title);
#endif

emptybailout:

  ENTER_GRAPH_MUTEX;

  reset_web(); 

  init_view();

if (memdebug) memory_report();

  push_commandfd(newfd,name); /* start #include stack */

#ifdef __WIN32__
if ( heapcheck() < 0 )
  kb_error(1324,"Internal error: Corrupt heap.\n",UNRECOVERABLE);

#endif

  datafile_flag = 1;  /* so parser knows */
  datafile_input_flag = 1;  /* so lex input knows */
  cmdptr = 0;

  if ( newfd ) 
    initialize();
  LEAVE_GRAPH_MUTEX;

  datafile_flag = 0;
  if ( read_depth > 0 )
        cmdfile_stack[read_depth-1].line = line_no;

  if ( datafile_view_flag )
  { int i,j;
    REAL sum; 

    for ( sum = 0.0, i = 0 ; i < 3 ; i++ )
      for ( j = 0 ; j < 3 ; j++ ) sum += fabs(view[i][j]);
    overall_size = 3/sum;
    dont_resize_flag = 1;
  }
  else
  { 
    resize(); 
  }
  graph_new_surface(); /* tell graphics we have new one */

  if ( parse_errors ) 
  { while ( (read_depth > 1) ) pop_commandfd();
     kb_error(1325,"Invalid datafile.  Surface may not be in a consistent state.\n",RECOVERABLE);
  }

  run_checks();
  update_display();
  
  #ifndef MPI_EVOLVER
  calc_content(Q_ENERGY|Q_FIXED|Q_INFO|Q_RENORMALIZE);
  if ( web.torus_flag ) fix_volconst();
  calc_pressure();
  calc_energy();  /* just to get initial total area */
  target_length = web.total_area; /* for square curvature string model */
  if ( OOGL_flag ) ask_wrap_display();
  #endif 
} // end startup()

#ifdef THREADS
/****************************************************************************
*****************************************************************************
    Multi-threading for multi-processing with shared memory.
****************************************************************************/

void thread_stage_setup (void);

/*****************************************************************************
*
* function: task_caller()
*
* purpose: provide common place for various type worker threads to
*          call the desired task.
*/
void task_caller(int thread_tasknum)
{ 
  struct thread_data *data = GET_THREAD_DATA;
  long long int now;
  data->task_state = 1;

PROF_NOW(now);
(void)now;  /* unused without profiling */
#ifdef _MSC_VER
data->stagestart[0] = now;
#endif

PROF_START(task_caller)
  switch ( thread_tasknum )
    {
      case TH_PROJECT_ALL_TEST: thread_project_all(TEST_MOVE); break;
      case TH_PROJECT_ALL_ACTUAL: thread_project_all(ACTUAL_MOVE); break;
      case TH_CALC_FACET_ENERGY:
             data->total_energy = data->total_area = 0.0;
             data->euclidean_area = 0.0;
             thread_calc_facet_energy(); break;
      case TH_CALC_FACET_FORCES: thread_calc_facet_forces(); break;
      case TH_MULTI_CALC_QUANT: 
             data->euclidean_area = 0.0;
             multi_calc_quants(m_type); break;
      case TH_MULTI_QUANT_GRADS: m_calc_quant_grads(m_type); break;
      case TH_FIX_GRADS: m_fix_grads(); break;
      case TH_MULTI_QUANT_HESS: 
             m_calc_quant_hess(m_type,m_mode,m_rhs[data->worker_id],
                m_linsys+data->worker_id); 
             break;
      case TH_MOVE_VERTICES: thread_move_vertices(); break;
      case TH_CALC_FACET_VOLUME: thread_calc_facet_volume(); break;
      case TH_CALC_EDGE_CON_VOLUME: thread_calc_edge_con_volume(); break;
      case TH_CALC_EDGES: thread_calc_edges(); break;
      default: sprintf(errmsg,"Invalid thread task: %d\n",thread_tasknum);
               kb_error(2192,errmsg,UNRECOVERABLE);
    }
PROF_FINISH(task_caller)

#ifdef  ZZZZZ
if(verbose_flag)
{ char *taskname;
  switch ( thread_tasknum )
    {
      case TH_PROJECT_ALL_TEST: taskname="thread_project_all"; break;
      case TH_PROJECT_ALL_ACTUAL: taskname="thread_project_all"; break;
      case TH_CALC_FACET_ENERGY:
             taskname="thread_calc_facet_energy"; break;
      case TH_CALC_FACET_FORCES: taskname="thread_calc_facet_forces"; break;
      case TH_MULTI_CALC_QUANT: taskname="multi_calc_quants"; break;
      case TH_MULTI_QUANT_GRADS: taskname="m_calc_quant_grads"; break;
      case TH_FIX_GRADS: taskname="m_fix_grads"; break;
      case TH_MULTI_QUANT_HESS: taskname="m_calc_quant_hess"; break;
      case TH_CALC_FACET_VOLUME: taskname="thread_calc_facet_volume"; break;
      case TH_CALC_EDGE_CON_VOLUME: taskname="thread_calc_edge_con_volume"; break;
      default: taskname="default";
    }
printf("%30s",taskname);
PROF_PRINT(task_caller)
}
#endif

  data->task_state = 2;

} // end task_caller()

/*****************************************************************************
*
* function: worker_task()
*
* purpose: Do a worker thread's part of a task. An error in a worker can't
*          jump to the main thread's recovery point, so thread_error()
*          comes back here, and thread_launch() reports the error when all
*          the workers are done.
*/
static int  thread_error_mode;   /* kb_error() mode, 0 if no error */
static int  thread_error_num;
static char thread_error_msg[1000];

void worker_task(struct thread_data *data)
{ 
  if ( setjmp(m_jumpbuf[data->worker_id]) == 0 )
    task_caller(thread_task);
  else
  { data->stack_top = data->eval_stack;
    data->frame_spot = 0;
    data->attr_depth = 0;
    data->attr_formulas = 0;
    if ( thread_stages ) /* so others don't wait for this one */
      SET_THREAD_STAGE(thread_stages+data->worker_id,THREAD_FAILED_STAGE);
  }
} // end worker_task()

/*****************************************************************************
*
* function: thread_error()
*
* purpose: Called first thing by kb_error(). In a worker thread, records an
*          error for the main thread to report and abandons the task. 
*          Only the first error of a task is kept.
* return:  1 if in worker thread and nothing more to do, 0 if kb_error()
*          should go on as usual.
*/
int thread_error(int errnum, char *emsg, int mode)
{ struct thread_data *data = threadflag ? GET_THREAD_DATA : NULL;

  if ( !data || (data == &default_thread_data) || 
       (data == &glutgraph_thread_data) ) 
    return 0;

  LOCK_WEB;
  if ( mode == WARNING )
  { int i;
    for ( i = 0 ; i < warnings_suppressed_count ; i++ )
      if ( errnum == warnings_suppressed[i] ) break;
    if ( (i >= warnings_suppressed_count) && !break_on_warning 
            && !exit_after_warning )
    { char text[sizeof(thread_error_msg)+50];
      sprintf(text,"WARNING %d: %.*s\n",errnum,
          (int)sizeof(thread_error_msg),emsg ? emsg : "");
      erroutstring(text);
      add_warning_message(text);
      if ( break_after_warning ) breakflag = BREAKAFTERWARNING;
    }
    if ( (i < warnings_suppressed_count) || 
                !(break_on_warning || exit_after_warning) )
    { UNLOCK_WEB;
      return 1;
    }
  }
  if ( thread_error_mode == 0 )
  { thread_error_mode = mode;
    thread_error_num = errnum;
    strncpy(thread_error_msg,emsg ? emsg : "",sizeof(thread_error_msg)-1);
  }
  UNLOCK_WEB;

  longjmp(m_jumpbuf[data->worker_id],1);
  return 1;
} // end thread_error()

/*****************************************************************************
*
* function: thread_start_stage()
*
* purpose: Called by a worker when about to start a stage. Waits until the
*          others are done with everything that elements of this stage may
*          share with them. An element in the last stage of a worker may
*          have vertices in the first stage of the next worker. The extra
*          stage of worker 0 is for elements that can have vertices anywhere, 
*          so that has to wait for everybody.
*/
static void thread_wait_stage(int proc, int stage)
{ int spins = 0;
  while ( GET_THREAD_STAGE(thread_stages+proc) < stage )
    if ( ++spins > 10000 )
    { /* maybe more threads than processors */
#ifdef PTHREADS
      sched_yield();
#endif
      spins = 0;
    }
} // end thread_wait_stage()

void thread_start_stage(int proc, int stage)
{ 
  SET_THREAD_STAGE(thread_stages+proc,stage);
  if ( stage < max_thread_stages )
    thread_wait_stage((proc == nprocs-1) ? 0 : proc+1,stage);
  else
  { int p;
    for ( p = 0 ; p < nprocs ; p++ )
      if ( p != proc ) thread_wait_stage(p,stage);
  }
} // end thread_start_stage()

/*****************************************************************************
*
* function: thread_end_stages()
*
* purpose: Called by a worker when done with all its stages.
*/
void thread_end_stages(int proc, int maxstage)
{ SET_THREAD_STAGE(thread_stages+proc,maxstage);
} // end thread_end_stages()

/*****************************************************************************
*
* function: finish_threads()
*
* purpose: Called by thread_launch() when all the workers are done. Reports
*          any error, and combines the results of the workers.
*/
static void finish_threads(int task)
{ int i;

  if ( thread_error_mode )
  { int mode = thread_error_mode;
    thread_error_mode = 0;
    kb_error(thread_error_num,thread_error_msg,mode);
  }

  switch ( task )
  { case TH_CALC_FACET_ENERGY:
      for ( i = 0 ; i < nprocs ; i++ )
      { web.total_energy += thread_data_ptrs[i]->total_energy;
        web.total_area   += thread_data_ptrs[i]->total_area;
        euclidean_area   += thread_data_ptrs[i]->euclidean_area;
      }
      break;
    case TH_MULTI_CALC_QUANT:
      for ( i = 0 ; i < nprocs ; i++ )
        euclidean_area   += thread_data_ptrs[i]->euclidean_area;
      break;
  }
} // end finish_threads()
#endif

#ifdef WINTHREADS
/*****************************************************************************
*
* function: winthread_worker()
*
* purpose: Main winthread worker function.  Waits for wakeup call and
*          then executes task.
*
*/

DWORD WINAPI winthread_worker( void * arg )
{ struct thread_data *data = (struct thread_data *)arg;

  /* set per-thread data */
  TlsSetValue(thread_data_key,(void*)data);
 
  /* Set affinity mask.  Actually seems to hurt. */ 
  /*
  SetThreadAffinityMask(threadlist[data->worker_id],1<<data->worker_id);
  */
  
  /* Loop waiting for wakeup calls.  Use single event rather than event */
  /* for each type of task since MAXIMUM_WAIT_OBJECTS is 64. */
  for (;;)
  { 
    /* Only the last thread may signal, so use the returned count; another 
       thread could change busythreads before it is read again. */
    if ( InterlockedDecrement(&busythreads) == 0 )
    { 
      ResetEvent(workthread_wakeup); 
      SetEvent(barrier_event);
    }
    WaitForSingleObject(barrier_event,INFINITE);
    if ( InterlockedDecrement(&barrier_count) == 0 )
       SetEvent(mainthread_wakeup);
    WaitForSingleObject(workthread_wakeup,INFINITE);
    worker_task(data);
  }
} // end winthread_worker()
#endif

#ifdef PTHREADS
/*****************************************************************************
*
* function: pthread_worker()
*
* purpose: Main pthreads worker function.  Waits for wakeup call and
*          then executes task.
*          arg is thread data area.
*/

void *pthread_worker( void * arg )
{ struct thread_data *data = (struct thread_data *)arg;

  /* set per-thread data */
  pthread_setspecific(thread_data_key,(void*)data);
  
  for (;;)
  { 
    /* barrier song and dance to let main thread know workers are waiting */
    pthread_mutex_lock(&thread_mutex);
    busythreads--;
    if ( busythreads == 0 )
      pthread_cond_signal(&mainthread_wakeup);
    while ( data->task_serial_number == launch_count )
      pthread_cond_wait(&workthread_wakeup,&thread_mutex);
    data->task_serial_number = launch_count;
    pthread_mutex_unlock(&thread_mutex);

#ifdef PTHREAD_LOG
{ /* log thread event */
   rdtsc(data->events[data->eventcount].time_low,
         data->events[data->eventcount].time_high);
  data->events[data->eventcount].type = thread_task;
  data->eventcount++;
}
#endif

    worker_task(data);

#ifdef PTHREAD_LOG
{ /* log thread event */
   rdtsc(data->events[data->eventcount].time_low,
         data->events[data->eventcount].time_high);
  data->events[data->eventcount].type = -thread_task;
  data->eventcount++;
}
#endif
  }
  return NULL;
} /* end pthread_worker() */
#endif

#ifdef THREADS
/**************************************************************************
*
* function: pcomp()
*
* purpose: comparison function for sorting partition coordinates.
*/
struct pcoord { REAL p_coord; vertex_id v_id; };

int pcomp(struct pcoord *a, struct pcoord *b)
{
  if ( a->p_coord < b->p_coord ) return -1;
  if ( a->p_coord > b->p_coord ) return  1;
  return 0;
} // end pcomp()

/*******************************************************************************
*
* function: merge_bands()
*
* purpose: Find band for an element, taking one control point at a time.
*          A vertex's band number runs through the stages of processor 0,
*          then of processor 1, etc.
* return:  Band b if all points so far in b and b+1 (or just in b), or 
*          BIG_BAND if there is no such b.  With symmetry wraps, the 
*          first band is next after the last.
*/
#define BIG_BAND 1000000
#define ONE_BAND 0x10000000  /* flag, so far only in band b itself */

static int merge_bands(int band, vertex_id v_id)
{ int proc = *(int*)get_extra(v_id,v_partition_proc_attr);
  int stage = *(int*)get_extra(v_id,v_partition_stage_attr);
  int vband = stage + max_thread_stages*proc;
  int bands = nprocs*max_thread_stages;
  int b = band & ~ONE_BAND;

  if ( band < 0 ) return vband | ONE_BAND;
  if ( b == BIG_BAND || b == vband ) return band;
  if ( (vband == b+1) || 
       (web.symmetry_flag && (b == bands-1) && (vband == 0)) )
    return b;
  if ( (band & ONE_BAND) && ((vband == b-1) || 
       (web.symmetry_flag && (b == 0) && (vband == bands-1))) )
    return vband;
  return BIG_BAND;
} // end merge_bands()

static void band_to_stage(int band, int *proc, int *stage)
{ band = (band < 0) ? BIG_BAND : (band & ~ONE_BAND);
  if ( band == BIG_BAND )
  { *proc = 0; *stage = max_thread_stages; }
  else
  { *proc = band/max_thread_stages;
    *stage = band % max_thread_stages;
  }
} // end band_to_stage()

/*******************************************************************************
*
* function: make_thread_lists()
*
* purpose: Construct per-stage element lists for all processors,
*          based on the partition_proc and partition_stage attributes.
*          Called by thread_stage_setup() or by the user command make_thread_lists.
*/
void make_thread_lists(void)
{ int i,proc,stage;
  vertex_id v_id;
  edge_id e_id;
  facet_id f_id;
  struct thread_stages_data *th;

   for ( proc = 0 ; proc < nprocs ; proc++ )
    for ( stage = 0 ; stage < MAXTHREADSTAGES ; stage++ )
      thread_stages[proc].counts[VERTEX][stage] = 0;

   max_thread_stages = 0;

   FOR_ALL_VERTICES(v_id) 
   { proc = *(int*)get_extra(v_id,v_partition_proc_attr);
     stage = *(int*)get_extra(v_id,v_partition_stage_attr);
     if ( proc < 0 )
     { sprintf(errmsg,"Illegal negative value of vertex %s v_partition_proc: %d\n",
          ELNAME(v_id),proc);
       kb_error(5991,errmsg,RECOVERABLE);
     }
     if ( proc >= nprocs )
     { sprintf(errmsg,"Vertex %s v_partition_proc %d exceeds number of threads %d\n",
          ELNAME(v_id),proc,nprocs);
       kb_error(5992,errmsg,RECOVERABLE);
     }
     if ( stage < 0 )
     { sprintf(errmsg,"Illegal negative value of vertex %s v_partition_stage: %d\n",
          ELNAME(v_id),stage);
       kb_error(5993,errmsg,RECOVERABLE);
     }
     if ( stage >= MAXTHREADSTAGES )
     { sprintf(errmsg,"Vertex %s v_partition_stage %d exceeds allowed maximum %d\n",
          ELNAME(v_id),proc,MAXTHREADSTAGES-1);
       kb_error(5994,errmsg,RECOVERABLE);
     }
     if ( stage >= max_thread_stages )
       max_thread_stages = stage+1;

     th = thread_stages+proc;
     if ( th->counts[VERTEX][stage] >= th->allocated[VERTEX][stage] )
     { int newalloc = th->allocated[VERTEX][stage] + 10
                 + 2*web.skel[VERTEX].count/(nprocs*max_thread_stages);
       th->blocks[VERTEX][stage] = (element_id *)kb_realloc(
            (char*)(th->blocks[VERTEX][stage]),newalloc*sizeof(element_id));
       th->allocated[VERTEX][stage] = newalloc;
     }
     th->blocks[VERTEX][stage][th->counts[VERTEX][stage]++] = v_id;
   }

   for ( proc = 0 ; proc < nprocs ; proc++ )
    for ( stage = 0 ; stage < max_thread_stages ; stage++ )
      thread_stages[proc].counts[EDGE][stage] = 0;
   thread_stages[0].counts[EDGE][max_thread_stages] = 0;

   /* An element goes in the stage of the lowest band any of its control
      points is in, if they are all in that band and the next one. */
   FOR_ALL_EDGES(e_id) 
   { int band = -1;

     if ( web.representation != SIMPLEX && web.modeltype == LINEAR )
     { band = merge_bands(band,get_edge_tailv(e_id)); 
       band = merge_bands(band,get_edge_headv(e_id)); 
     }
     else
     { vertex_id *v = get_edge_vertices(e_id);
       for ( i = 0 ; i < web.skel[EDGE].ctrlpts ; i++ )
         band = merge_bands(band,v[i]);
     }
     band_to_stage(band,&proc,&stage);

     th = thread_stages+proc;
     if ( th->counts[EDGE][stage] >= th->allocated[EDGE][stage] )
     { int newalloc = th->allocated[EDGE][stage] + 10
                 + 2*web.skel[EDGE].count/(nprocs*max_thread_stages);
       th->blocks[EDGE][stage] = (element_id *)kb_realloc(
            (char*)(th->blocks[EDGE][stage]),newalloc*sizeof(element_id));
       th->allocated[EDGE][stage] = newalloc;
     }
     th->blocks[EDGE][stage][th->counts[EDGE][stage]++] = e_id;
     *((int *)(get_extra(e_id,e_partition_proc_attr))) = proc;
     *((int *)(get_extra(e_id,e_partition_stage_attr))) = stage;
   }
   thread_stages[0].counts[VERTEX][max_thread_stages] = 0;

   for ( proc = 0 ; proc < nprocs ; proc++ )
    for ( stage = 0 ; stage < max_thread_stages ; stage++ )
      thread_stages[proc].counts[FACET][stage] = 0;
   thread_stages[0].counts[FACET][max_thread_stages] = 0;

   FOR_ALL_FACETS(f_id) 
   { int band = -1;

     if ( web.representation != SIMPLEX && web.modeltype == LINEAR )
     { facetedge_id fe = get_facet_fe(f_id);
       for ( i = 0 ; (i < FACET_VERTS) && valid_id(fe) ; i++ )
       { band = merge_bands(band,get_fe_headv(fe)); 
         fe = get_next_edge(fe);
       }
     }
     else if ( web.representation != SIMPLEX && web.modeltype == QUADRATIC )
     { facetedge_id fe = get_facet_fe(f_id);
       for ( i = 0 ; (i < FACET_VERTS) && valid_id(fe) ; i++ )
       { band = merge_bands(band,get_fe_headv(fe)); 
         band = merge_bands(band,get_fe_midv(fe)); 
         fe = get_next_edge(fe);
       }
     }
     else
     { vertex_id *v = get_facet_vertices(f_id);
       for ( i = 0 ; i < web.skel[FACET].ctrlpts ; i++ )
         band = merge_bands(band,v[i]);
     }
     band_to_stage(band,&proc,&stage);

     th = thread_stages+proc;
     if ( th->counts[FACET][stage] >= th->allocated[FACET][stage] )
     { int newalloc = th->allocated[FACET][stage] + 10
                 + 2*web.skel[FACET].count/(nprocs*max_thread_stages);
       th->blocks[FACET][stage] = (element_id *)kb_realloc(
            (char*)(th->blocks[FACET][stage]),newalloc*sizeof(element_id));
       th->allocated[FACET][stage] = newalloc;
     }
     th->blocks[FACET][stage][th->counts[FACET][stage]++] = f_id;
     *((int *)(get_extra(f_id,f_partition_proc_attr))) = proc;
     *((int *)(get_extra(f_id,f_partition_stage_attr))) = stage;
   }


  partition_timestamp = global_timestamp;
}

/**************************************************************************
*
* function: thread_stage_setup()
*
* purpose: Initialize element lists for thread stages.
*/

REAL oblique_coeff[MAXCOORD] = { 0.123458010988482,1.087072702850924,
  0.827769070277524,0.462988927027};

void thread_stage_setup(void)
{ int i,pcount,pspot,perstage;
  vertex_id v_id;
  int proc,stage;
  struct pcoord *pcoords;
  int one = 1;

  max_thread_stages = 2;  /* simple 1-D partitioning */

  if ( web.symmetry_flag && sym_wrap )
  { /* some wrap functions initialize themselves at first use, and that 
       should not be in several threads at once */
    REAL x[MAXCOORD],y[MAXCOORD];
    for ( i = 0 ; i < MAXCOORD ; i++ ) x[i] = y[i] = 0.0;
    (*sym_wrap)(x,y,0);
  }
  
  /* Make sure vertex partitioning coord exists */
  v_partition_coord_attr = find_attribute(VERTEX,"v_partition_coord");
  if ( v_partition_coord_attr < 0 )
  { v_partition_coord_attr = add_attribute(VERTEX,"v_partition_coord",
        REAL_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }

  /* default for now: use oblique coordinate as partition coordinate */
  FOR_ALL_VERTICES(v_id)
  { int i;
    REAL sum = 0.0;
    REAL *x = get_coord(v_id);
    for ( i = 0 ; i < SDIM ; i++ )
      sum += oblique_coeff[i]*x[i];
    *((REAL*)(get_extra(v_id,v_partition_coord_attr))) = sum;
  }
  
  v_partition_stage_attr = find_attribute(VERTEX,"v_partition_stage");
  if ( v_partition_stage_attr < 0 )
  { v_partition_stage_attr = add_attribute(VERTEX,"v_partition_stage",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  v_partition_proc_attr = find_attribute(VERTEX,"v_partition_proc");
  if ( v_partition_proc_attr < 0 )
  { v_partition_proc_attr = add_attribute(VERTEX,"v_partition_proc",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  
  e_partition_stage_attr = find_attribute(EDGE,"e_partition_stage");
  if ( e_partition_stage_attr < 0 )
  { e_partition_stage_attr = add_attribute(EDGE,"e_partition_stage",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  e_partition_proc_attr = find_attribute(EDGE,"e_partition_proc");
  if ( e_partition_proc_attr < 0 )
  { e_partition_proc_attr = add_attribute(EDGE,"e_partition_proc",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  
  f_partition_stage_attr = find_attribute(FACET,"f_partition_stage");
  if ( f_partition_stage_attr < 0 )
  { f_partition_stage_attr = add_attribute(FACET,"f_partition_stage",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  f_partition_proc_attr = find_attribute(FACET,"f_partition_proc");
  if ( f_partition_proc_attr < 0 )
  { f_partition_proc_attr = add_attribute(FACET,"f_partition_proc",
        INTEGER_TYPE,0,&one,0,NULL,MPI_NO_PROPAGATE);
  }
  
  /* Find percentiles, for load balancing */
  pcoords = (struct pcoord*)temp_calloc(web.skel[VERTEX].count,
                 sizeof(struct pcoord));
  pcount = 0;
  FOR_ALL_VERTICES(v_id)
  { pcoords[pcount].p_coord = *((REAL*)(get_extra(v_id,v_partition_coord_attr)));
    pcoords[pcount].v_id = v_id;
    pcount++;
  } 
  qsort((char*)pcoords,pcount,sizeof(struct pcoord),FCAST pcomp);
  pspot = 0;
  perstage = pcount/(nprocs*max_thread_stages) + 1;
  for ( proc = 0 ; proc < nprocs ; proc++ )
  {
    for ( stage = 0 ; stage < max_thread_stages ; stage++ )
    { 
       for ( i = 0 ;  (i < perstage) && (pspot < pcount) ; i++,pspot++ )
       { *((int *)(get_extra(pcoords[pspot].v_id,v_partition_proc_attr))) = proc;
         *((int *)(get_extra(pcoords[pspot].v_id,v_partition_stage_attr))) = stage;
       }
    }
  }
  temp_free((char*)pcoords);

  if ( thread_stages == NULL )
    thread_stages = (struct thread_stages_data*)mycalloc(nprocs,
                         sizeof(struct thread_stages_data));

  /* set up all element's stage lists */
  make_thread_lists();

} /* end thread_stage_setup */

#else

void make_thread_lists()
{ return; 
}

#endif

#ifdef WINTHREADS
/**************************************************************************
*
* function: thread_launch()
*
* purpose: Send signal to launch worker threads, after initializing
*          global iteration variable.
*/

void thread_launch(int task, int element_type)
{ int i,j,proc;
  long long int now=0;
  
  PROF_NOW(now);
  thread_launch_start = now;

  global_id = web.skel[element_type].used;  /* in case no threads */

  if ( partition_timestamp < top_timestamp )
    thread_stage_setup();
  for ( proc = 0 ; proc < nprocs ; proc++ )
    thread_stages[proc].stage = thread_stages[proc].spot = 0;

  thread_task = task; 
  ResetEvent(mainthread_wakeup);  /* just to be sure */
  busythreads = procs_requested;
  ResetEvent(barrier_event);
  barrier_count = procs_requested;
  SetEvent(workthread_wakeup);
  WaitForSingleObject(mainthread_wakeup,INFINITE);

  finish_threads(task);

  PROF_NOW(now);
  thread_launch_end = now;

if ( verbose_flag )
{
/* print detailed clock timing */
printf("thread_launch_start   %12I64X\n",thread_launch_start-thread_launch_start);
for (i = 0 ; i <= max_thread_stages ; i++ )
  printf("task 0 stage %d start: %12I64X end: %12I64X\n",i,
    thread_data_ptrs[0]->stagestart[i]-thread_launch_start,
    thread_data_ptrs[0]->stageend[i]-thread_launch_start);
for ( j = 1; j < nprocs ; j++ )
{ for (i = 0 ; i < max_thread_stages ; i++ )
    printf("task 1 stage %d start: %12I64X end: %12I64X\n",i,
      thread_data_ptrs[j]->stagestart[i]-thread_launch_start,
      thread_data_ptrs[j]->stageend[i]-thread_launch_start);
}
printf("thread_launch_end     %12I64X\n",thread_launch_end-thread_launch_start);
}

} // end thread_launch()
#endif

#ifdef PTHREADS
/**************************************************************************
*
* function: thread_launch()
*
* purpose: Send signal to launch worker threads, after initializing
*          global iteration variable.
* Note: A wakeup signal only reaches threads already waiting, and a thread can
* also wake up without one, so launch_count and busythreads tell the threads
* whether there really is something to do.
*/

void thread_launch(int task, int element_type)
{ int i,proc;

  if ( this_thread != main_thread_id )
    kb_error(5995,
      "An expression evaluated by a worker thread needs a quantity that has to be recalculated.  Try without the -p option.\n",
        RECOVERABLE);

  global_id = web.skel[element_type].used;
  for ( i = 0 ; i < nprocs ; i++ )
  { /* make sure we are starting with an actual element */
    while ( valid_id(global_id) && !valid_element(global_id) )
      global_id = elptr(global_id)->forechain;
 
    thread_data_ptrs[i]->iteration_id = global_id;
    if ( valid_id(global_id) )
      global_id = elptr(global_id)->forechain;
     
  }
  if ( partition_timestamp < top_timestamp )
    thread_stage_setup();
  for ( proc = 0 ; proc < nprocs ; proc++ )
    thread_stages[proc].stage = thread_stages[proc].spot = 0;

  thread_task = task; 
  pthread_mutex_lock(&thread_mutex);  /* wait for last thread to wait */
  busythreads = procs_requested;
  launch_count++;
  pthread_cond_broadcast(&workthread_wakeup);

  /* wait for workers to begin waiting; */
  while ( busythreads > 0 )
    pthread_cond_wait(&mainthread_wakeup,&thread_mutex);
  pthread_mutex_unlock(&thread_mutex);

#ifdef PTHREAD_LOG
{ /* log thread event */
   rdtsc(main_events[main_eventcount].time_low,
         main_events[main_eventcount].time_high);
  main_events[main_eventcount].type = 0;
  main_eventcount++;
}
#endif

  finish_threads(task);
} // end thread_launch()
#endif

#ifndef THREADS
void thread_launch(int task, int element_type)
{ sprintf(errmsg,"Internal error. Function thread_launch called in non-threaded Evolver. Task %d, type %d.\n",task,element_type);
  kb_error(2193,errmsg,RECOVERABLE);
}
#endif



#ifdef THREADS
/**************************************************************************
*
* function: thread_next_element()
*
* purpose: Get next element on task list for a calling thread.
*          Assumes global_id initialized to first element of 
*          appropriate element list.  Goes until end of list, not
*          sentinel, so to be used for functions that don't modify
*          the element list.
*
*  Performance note: with two processors, get twice as many thread_locks
*  as thread_unlocks!!  Get about half as many web_locks as web_unlocks.
*/


element_id thread_next_element(void)
{ element_id id;
  int proc,nextproc;
  int eltype;
  struct thread_stages_data *th;
  struct thread_data *data;

  long long int now=0;  /* for timing */
  (void)now;  /* unused without profiling */

  /* First, in case multithreading not being used */
  if ( threadflag == 0 )
  {
    while ( valid_id(global_id) & !valid_element(global_id) )
      global_id = elptr(global_id)->forechain;
    if ( !valid_id(global_id) ) return NULLID;

    id = global_id;
    global_id = elptr(id)->forechain;
    return id;
  }

  data = GET_THREAD_DATA;
  proc = data->worker_id;
  th = thread_stages + proc;
  eltype = id_type(global_id);
  for (;;)  /* loop just for case when starting new stage */
  {
    if ( th->spot < th->counts[eltype][th->stage] )
    { id = th->blocks[eltype][th->stage][th->spot++];
      break;
    }
    else
    { th->stage++;  /* signify done */
#ifdef _MSC_VER
PROF_NOW(now);
data->stageend[th->stage-1] = now;
#endif
      th->spot = 0;
      if ( th->stage == ((proc==0) ? max_thread_stages+1 : max_thread_stages) )
      { id = NULLID;
        break;
      }
      else /* look for next stage */
      { if ( th->stage < max_thread_stages )
        {  nextproc = (proc == nprocs - 1) ? 0 : proc+1;
           while ( thread_stages[nextproc].stage < th->stage ) ;  /* wait */
        }
        else /* proc 0 to do big elements */
        { for ( nextproc = 1 ; nextproc < nprocs ; nextproc++ )
           while ( thread_stages[nextproc].stage < th->stage ) ;  /* wait */
        }  
#ifdef _MSC_VER
PROF_NOW(now);
data->stagestart[th->stage] = now;
#endif
      }
    }
  } 
  return id;
} // end thread_next_element()
#endif

/***************************************************************************
*
*/

#ifdef WINTHREADS
/* Indirection to lock functions to avoid including windows.h everywhere */
int mylock_element(element_id id)
{  (void)id;
   if ( TryEnterCriticalSection(element_mutex_ptr)==0 )
    {EnterCriticalSection(element_mutex_ptr);
     element_locks++;
    }
   else element_unlocks++; 
   return 0;  /* so can be used in conditionals */
}
int myunlock_element(element_id id)
{  (void)id;
   LeaveCriticalSection(element_mutex_ptr); 
   return 0;
}
int mylock_web(void)
{  if ( TryEnterCriticalSection(web_mutex_ptr)==0 )
    {EnterCriticalSection(web_mutex_ptr);
     web_locks++;
    }
   else web_unlocks++; 
   return 0;
}
int myunlock_web(void)
{  LeaveCriticalSection(web_mutex_ptr); 
   return 0;
}
struct thread_data *win_get_thread_data(DWORD key)
{ return (struct thread_data *)TlsGetValue(key);
}
#endif

#ifdef PTHREADS
/* Spin locks, good for short critical sections. Elements share a table of 
   locks, so a thread must not lock a second element while it has one. */
#define ELEMENT_LOCKS 1024  /* power of 2 */
static int element_lock_table[ELEMENT_LOCKS];
#define ELEMENT_LOCK(id) \
   (element_lock_table + ((ordinal(id)*8 + id_type(id)) & (ELEMENT_LOCKS-1)))

int mylock_element(element_id id)
{ int *lock = ELEMENT_LOCK(id);
  int spins = 0;
  while ( __atomic_exchange_n(lock,1,__ATOMIC_ACQUIRE) != 0 )
    if ( ++spins > 1000 )
    { sched_yield();
      spins = 0;
    }
  return 0;  /* so can be used in conditionals */
}
int myunlock_element(element_id id)
{ __atomic_store_n(ELEMENT_LOCK(id),0,__ATOMIC_RELEASE);
  return 0;
}
#endif

/**************************************************************************
*
* function: find_cpu_speed()
* 
* purpose: tries to find out current CPU speed for profiling reports.
*/
void find_cpu_speed(void)
{
#if defined(_MSC_VER) && defined(PROFILING)
  { /* use high-performance counter to estimate frequency */
    LARGE_INTEGER freq,start,finish;
    long long int profstart,profnow;
    QueryPerformanceFrequency(&freq);
    PROF_NOW(profstart);
    PROF_NOW(profnow);
    QueryPerformanceCounter(&start);
    do {
      if ( profnow - profstart <= 0 )
      { /* something wrong; maybe hibernated in middle of loop! */
        return;
      }
      PROF_NOW(profnow);
    }
    while ( profnow - profstart < 100000000 );
    QueryPerformanceCounter(&finish);
    cpu_speed = (profnow-profstart)/
             ((finish.QuadPart-start.QuadPart)/(double)freq.QuadPart);
  }
#else
   cpu_speed = 3e9;  /* rough guess */
#endif
} // end find_cpu_speed()



