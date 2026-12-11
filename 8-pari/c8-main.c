/*
  c8: targeted Hunter search for primitive octic fields.

  Polynomials x^8 + A1 x^7 + ... + A8 are enumerated in the order
  A1, A2, A8, A3, A4, A5, A6, A7, as in the other degrees.  Bounds:
    - Hunter's T_2 bound (with gamma_7^7 = 64) and 0 <= A1 <= 4;
    - |S_k| <= Pohst's bounds for k = 3..7 (pohst_thing), the lower
      bound for S_4 from S_2 and S_3, and |A8| <= (T_2/8)^4;
    - A3 >= 0 when A1 = 0 (alpha -> -alpha);
    - A5 = a_{n-3} through the reciprocal roots:
        |A5| <= |A8| C(8,3) (S_{-1}/8)^3;
    - A7 = a_{n-1}: |A7| <= |A8| min(S_{-1}, sqrt(2 A6/A8 + S_{-2})).
  Local conditions come from the input files (or, for a tame pattern with
  no file, from the congruences mod p of tgen.c), and the modular
  discriminant filter is applied to every polynomial before the exact
  discriminant.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/time.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>
#include "c-target.h"
#include "c-doout.h"

/* Parallel search: the workers walk the same loops in the same order and
   claim the A8 values (one per iteration of the A8 loop) through a shared
   counter, so each is searched by exactly one worker. */
typedef struct {
  long next;                          /* next unclaimed work item */
  long polcount, postdisc, t2count, discfcount;
  long qf_tested, qf_rejected, qf_loops;
  double dmax;                        /* T_2 bound of the last case (for the log) */
} shared_t;
static shared_t *shared = NULL;
static long local_item = 0, want = 0;

static int claim(void)
{
  if(shared == NULL) return 1;
  if(local_item++ == want) {
    want = __sync_fetch_and_add(&shared->next, 1);
    return 1;
  }
  return 0;
}

/* centers[i] such that S_i/(-i) = A_i - centers[i], from Newton's
   identities S_k + A_1 S_(k-1) + ... + A_(k-1) S_1 + k A_k = 0. */
static double center(int i)
{
  double A[9], S[9], c;
  int k, j;

  A[1] = A1; A[2] = A2; A[3] = A3; A[4] = A4;
  A[5] = A5; A[6] = A6; A[7] = A7; A[8] = A8;
  for(k=1; k<i; k++) {
    S[k] = -k*A[k];
    for(j=1; j<k; j++) S[k] -= A[j]*S[k-j];
  }
  c = 0;
  for(j=1; j<i; j++) c -= A[j]*S[i-j];
  return c/i;
}

static void search(FILE *afile)
{
  long          sgn_n, j_p[10];
  register long i, count[10];
  long long     high[9], low[9], llval;
  long          ltop, vp;
  double        btmp, boundn, lval, newval, rbnd;

  for(j_p[0]=0; j_p[0]<=maxp[0]; ++j_p[0]) {
   for(j_p[1]=0; j_p[1]<=maxp[1]; ++j_p[1]) {
    for(j_p[2]=0; j_p[2]<=maxp[2]; ++j_p[2]) {
     for(j_p[3]=0; j_p[3]<=maxp[3]; ++j_p[3]) {
      for(j_p[4]=0; j_p[4]<=maxp[4]; ++j_p[4]) {
       for(j_p[5]=0; j_p[5]<=maxp[5]; ++j_p[5]) {
        for(j_p[6]=0; j_p[6]<=maxp[6]; ++j_p[6]) {
         for(j_p[7]=0; j_p[7]<=maxp[7]; ++j_p[7]) {

  if(verbosity>1) {
    printf("\nThis is case number %ld", j_p[0]+1);
    for(i=1; i<totprimes; i++) printf(" x %ld", j_p[i]+1);
    printf(" of %1ld", maxp[0]+1);
    for(i=1; i<totprimes; i++) printf(" x %ld", maxp[i]+1);
    printf("\n");
    fflush(stdout);
  }

  initcase(j_p);
  qf_setup(j_p);
  ltop = avma;

  /* ------------ A1 ---------- */
  do {
  for(count[1] = 0; 2*count[1]*arc[1] <= (DEG-2*shift[1]); count[1]++) {
    A1 = arc[1]*count[1] + shift[1];
    A2 = A3 = A4 = A5 = A6 = A7 = A8 = 0;
    myaffsi(A1, coefs[1]);
    for(i=3; i<=DEG; i++)
      bounds[i] = fpow(Dmaxroot + A1*A1/(1.0*DEG), i/2.0);
    boundn = fpow(Dmaxroot1/DEG, DEG/2.0);
    centers[2] = A1*A1*(DEG-1)/(2.0*DEG);

    if(init_all_primes(2,A1)) {
    do {
    high[2] = (long long) S2c_upper(Dmaxroot, 2);
    low[2] = (long long) S2c_lower(-Dmaxroot, 2);

    /* ------------ A2 ---------- */
    for(count[2] = low[2]; count[2] <= high[2]; count[2]++) {
      A2 = arc[2]*count[2] + shift[2];
      myaffsi(A2, coefs[2]);

      if(init_all_primes(DEG,A2)) {
      do {
      high[DEG] = (long long) A2c_upper(boundn, DEG, arc[DEG]);
      low[DEG] = (long long) A2c_lower(-boundn, DEG, arc[DEG]);
      if(verbosity>2) {
        printf("\nLoop at (%1ld,%1ld): A8 from %lld to %lld\n",
               count[1], count[2], low[DEG], high[DEG]);
        fflush(stdout);
      }

      /* ------------ A8 ---------- */
      for(count[DEG] = low[DEG]; count[DEG] <= high[DEG]; count[DEG]++) {
        An = arc[DEG]*count[DEG] + shift[DEG];
        if(An == 0 || mylabs(An) > boundn) continue;
        if(!claim()) continue;          /* another worker searches this A8 */
        myaffsi(An, coefs[DEG]);
        A3 = A4 = A5 = A6 = A7 = 0;

        if(init_all_primes(3,An)) {
        do {
        sgn_n = pohst_thing();
        centers[3] = center(3);
        low[3] = (long long) S2c_lower(-pbounds[3],3);
        high[3] = (long long) S2c_upper(pbounds[3],3);
        /* alpha -> -alpha fixes A1 = 0 and negates A3: take A3 >= 0 */
        if(A1 == 0 && low[3] < 0) low[3] = 0;

        /* ------------ A3 ---------- */
        for(count[3] = low[3]; count[3] <= high[3]; count[3]++) {
          A3 = arc[3]*count[3] + shift[3];
          myaffsi(A3, coefs[3]);
          A4 = A5 = A6 = A7 = 0;

          if(init_all_primes(4,A3)) {
          do {
          centers[4] = center(4);
          /* lower bound for S_4 from S_2 and S_3 */
          btmp = (Dmaxroot1-S2)*(Dmaxroot1-S2) - 2.0*S3*S3/(S2+Dmaxroot1);
          if(btmp > pbounds[4]) btmp = pbounds[4];
          low[4] = (long long) S2c_lower(-pbounds[4],4);
          high[4] = (long long) S2c_upper(btmp,4);

          /* ------------ A4 ---------- */
          for(count[4] = low[4]; count[4] <= high[4]; count[4]++) {
            A4 = arc[4]*count[4] + shift[4];
            myaffsi(A4, coefs[4]);
            A5 = A6 = A7 = 0;

            if(init_all_primes(5,A4)) {
            do {
            centers[5] = center(5);
            low[5] = (long long) S2c_lower(-pbounds[5],5);
            high[5] = (long long) S2c_upper(pbounds[5],5);
            /* A5 = a_{n-3}: |A5| <= |A8| C(8,3) (S_{-1}/8)^3 */
            rbnd = mylabs(An) * 56.0 * fpow(pbounds[1]/8.0, 3.0);
            llval = (long long) A2c_upper(rbnd, 5, arc[5]);
            if(llval < high[5]) high[5] = llval;
            llval = (long long) A2c_lower(-rbnd, 5, arc[5]);
            if(llval > low[5]) low[5] = llval;

            /* ------------ A5 ---------- */
            for(count[5] = low[5]; count[5] <= high[5]; count[5]++) {
              A5 = arc[5]*count[5] + shift[5];
              myaffsi(A5, coefs[5]);
              A6 = A7 = 0;

              if(init_all_primes(6,A5)) {
              do {
              centers[6] = center(6);
              low[6] = (long long) S2c_lower(-pbounds[6],6);
              high[6] = (long long) S2c_upper(pbounds[6],6);

              /* ------------ A6 ---------- */
              for(count[6] = low[6]; count[6] <= high[6]; count[6]++) {
                A6 = arc[6]*count[6] + shift[6];
                myaffsi(A6, coefs[6]);
                A7 = 0;

                if(init_all_primes(7,A6)) {
                do {
                centers[7] = center(7);
                low[7] = (long long) S2c_lower(-pbounds[7],7);
                high[7] = (long long) S2c_upper(pbounds[7],7);
                /* A7 = a_{n-1}: (A7/A8)^2 = S_{-2} + 2 A6/A8 */
                if((lval = (2.0*A6)/An + pbounds[2]) >= 0) {
                  lval = sqrt(lval)*mylabs(An);
                  newval = pbounds[1]*mylabs(An);
                  if(lval > newval) lval = newval;
                  llval = (long long) A2c_upper(lval,7,arc[7]);
                  if(llval < high[7]) high[7] = llval;
                  llval = (long long) A2c_lower(-lval,7,arc[7]);
                  if(llval > low[7]) low[7] = llval;

                  qf_newloop();
                  /* ------------ A7 ---------- */
                  for(count[7] = low[7]; count[7] <= high[7]; count[7]++) {
                    A7 = arc[7]*count[7] + shift[7];
                    polcount++;
                    if(!qf_test()) { avma = ltop; continue; }
                    myaffsi(A7, coefs[7]);

                    td = absi(discsr(a));
                    if(!gcmp0(td)) {
                      tdtmp = gcopy(td);
                      if(!ALTERNATING || Z_issquare(td)) {
                        for(i=0; i<totprimes; i++) {
                          vp = Z_pvalrem(td, gprimes[i], &tdtmp);
                          gaffect(tdtmp, td);
                        }
                        if(gcmp1(td)) {
                          if(polisirreducible(a)) {
                            pari_fprintf(afile, "%Ps\n", polredabs0(a,0));
                            fflush(afile);
                          }
                        } else if(Z_issquare(td)) {
                          postdisc++;
                          if(polisirreducible(a)) {
                            td = absi(discf(a));
                            discfcount++;
                            for(i=0; i<totprimes; i++) {
                              vp = Z_pvalrem(td, gprimes[i], &tdtmp);
                              gaffect(tdtmp, td);
                            }
                            if(gcmp1(td)) {
                              pari_fprintf(afile, "%Ps\n", polredabs0(a,0));
                              fflush(afile);
                            }
                          }
                        }
                      }
                    }
                    avma = ltop;
                  } /* A7 */
                }
                } while(next_all_primes(7,A6));
                }
              } /* A6 */
              } while(next_all_primes(6,A5));
              }
            } /* A5 */
            } while(next_all_primes(5,A4));
            }
          } /* A4 */
          } while(next_all_primes(4,A3));
          }
        } /* A3 */
        } while(next_all_primes(3,An));
        }
      } /* A8 */
      } while(next_all_primes(DEG,A2));
      }
    } /* A2 */
    } while(next_all_primes(2,A1));
    }
  } /* A1 */
  } while(next_all_primes(1,0));

         }
        }
       }
      }
     }
    }
   }
  }
}

static void usage(void)
{
  printf("usage: c8 [-a] [-jN] p1 p2 ...\n"
         "  -a   search all splitting types a-u at every prime (no prompts)\n"
         "  -jN  use N processes\n");
  exit(1);
}

int main(int argc, char * argv [])
{
  struct        timeval time1, time2;
  struct        timezone tzn;
  FILE          *afile;
  unsigned long timetot;
  long          j_p[10];
  char          s[512];
  char          *args[20];
  int           nargs = 0, all = 0, njobs = 1, k;
  static char   menu[20*32];

  /* options */
  args[nargs++] = argv[0];
  for(k=1; k<argc; k++) {
    if(strcmp(argv[k], "-a") == 0) all = 1;
    else if(strncmp(argv[k], "-j", 2) == 0) {
      const char *v = argv[k][2] ? argv[k]+2 : (k+1 < argc ? argv[++k] : NULL);
      if(v == NULL || (njobs = atoi(v)) < 1) usage();
    }
    else if(argv[k][0] == '-') usage();
    else if(nargs < 19) args[nargs++] = argv[k];
  }
  args[nargs] = NULL;
  if(all && nargs < 2) {
    printf("-a needs the primes on the command line\n");
    exit(1);
  }

  pari_init(2000000,500000);

  welcome();
  myinitprimes();
  getprimelist(nargs, args);
  initmygens();
  if(all) {
    long i;
    menu[0] = '\0';
    for(i=0; i<totprimes; i++) strcat(menu, "abcdefghijklmnopqrstu\n");
    menuin = fmemopen(menu, strlen(menu), "r");
    if(menuin == NULL) { perror("fmemopen"); exit(1); }
  }
  getsearchcases();

  makeoutfilename(s, j_p);

  afile = fopen("Current", "w");
  fprintf(afile, "Working on %s.\n", outfilename);
  fclose(afile);

  afile = fopen(s, "a");
  setvbuf(afile, NULL, _IOLBF, 0);   /* whole lines, so workers do not interleave */

  polcount = 0;
  postdisc = 0;
  t2count = 0;
  discfcount = 0;
  gettimeofday(&time1, &tzn);

  if(njobs == 1) {
    search(afile);
  } else {
    int w;
    shared = mmap(NULL, sizeof(shared_t), PROT_READ | PROT_WRITE,
                  MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if(shared == MAP_FAILED) { perror("mmap"); exit(1); }
    memset(shared, 0, sizeof(*shared));
    fflush(stdout); fflush(afile); fflush(logfile);
    for(w=0; w<njobs; w++) {
      pid_t pid = fork();
      if(pid < 0) { perror("fork"); exit(1); }
      if(pid == 0) {
        if(w > 0) verbosity = 0;        /* only the first worker reports progress */
        want = __sync_fetch_and_add(&shared->next, 1);
        search(afile);
        fflush(afile);
        __sync_fetch_and_add(&shared->polcount, polcount);
        __sync_fetch_and_add(&shared->postdisc, postdisc);
        __sync_fetch_and_add(&shared->t2count, t2count);
        __sync_fetch_and_add(&shared->discfcount, discfcount);
        __sync_fetch_and_add(&shared->qf_tested, qf_tested);
        __sync_fetch_and_add(&shared->qf_rejected, qf_rejected);
        __sync_fetch_and_add(&shared->qf_loops, qf_loops);
        if(w == 0) shared->dmax = Dmaxroot;
        _exit(0);
      }
    }
    while(wait(NULL) > 0) ;
    polcount = shared->polcount;  postdisc = shared->postdisc;
    t2count = shared->t2count;    discfcount = shared->discfcount;
    qf_tested = shared->qf_tested; qf_rejected = shared->qf_rejected;
    qf_loops = shared->qf_loops;
    Dmaxroot = shared->dmax;
  }

  if(verbosity>1) {
    printf("\nSearched ");
    plint(polcount);
    printf(" polynomials.  Poly disc check %1ld times, field disc check %1ld times.\n",
           postdisc, discfcount);
  }
  gettimeofday(&time2, &tzn);
  timetot = time2.tv_sec - time1.tv_sec;
  fprintf(logfile, "(%s", outfilename);
  fprintf(logfile, "), %1ld polynomials, %1ld seconds, %3.2f T2, %1ld past disc, %1ld past T2, %1ld discf\n",
          polcount, timetot, Dmaxroot, postdisc, t2count, discfcount);
  fflush(logfile);
  fclose(afile);
  printf("\nModular filter: %ld polynomials tested in %ld innermost loops, %ld rejected.",
         qf_tested, qf_loops, qf_rejected);
  printf("\nDone.\n");
  return 0;
}
