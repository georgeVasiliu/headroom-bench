#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N], b[3*N], C[N], dkbuf[N], E;
static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); } return -4*acc; }
static inline int delta_store(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); } return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dkbuf[k]; E+=d; }
static void descend(void){ int imp=1; while(imp){ imp=0; for(int j=0;j<N;j++){ int d=delta_only(j); if(d<0){ int dd=delta_store(j); applyflip(j,dd); imp=1; } } } }
static int isprime(int n){ if(n<2) return 0; for(int d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
static int bestE, besta[N]; static long tried=0;
static void tryseed(void){ sync_b(); compute(); descend(); tried++;
  if(E<bestE){ bestE=E; memcpy(besta,a,sizeof a);
    FILE*f=fopen("/work/best_struct.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); } }
int main(int argc,char**argv){
  bestE=1<<30;
  int p0=atoi(argv[1]), p1=atoi(argv[2]);
  for(int p=p0;p<=p1;p++){ if(!isprime(p)) continue;
    for(int s=0;s<p;s++){
      for(int z=0;z<2;z++){
        for(int i=0;i<N;i++){ int v=(i+s)%p; int q=1;
          if(v!=0){ q=1; for(int d=2;d*d<=v;d++){ if(v%d==0){ int e=0; while(v%d==0){v/=d;e++;} if(e%2){ q=-q; } } } if(v>1){ /* remaining prime factor */ 
              /* check if it's a perfect square remainder */ int r=(int)sqrt((double)v); if(r*r!=v) q=-q; } }
          else q = z? -1 : 1;
          a[i]=q;
        }
        tryseed();
      }
    }
  }
  printf("structured bestE %d tried %ld\n",bestE,tried);
  return 0;
}
