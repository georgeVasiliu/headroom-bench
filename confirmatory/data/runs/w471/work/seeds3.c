#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 178
#define TOPK 10
static int a[N+1];
static long topE[TOPK];
static int topSeq[TOPK][N+1];
static char topTag[TOPK][96];
static int ntop=0;
static long evals=0;

static long evalE(int *s){
  long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=s[i]*s[i+k]; E+=(long)c*c; }
  return E;
}
static int isprime(int x){ if(x<2) return 0; if(x%2==0) return x==2; for(int d=3;d*d<=x;d+=2) if(x%d==0) return 0; return 1; }
static int chi(int x,int p){ if(x%p==0) return 0; long r=1,b=x%p,e=(p-1)/2; while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1;} return r==1?1:-1; }

static void offer(int *s,const char*tag){
  long E=evalE(s); evals++;
  if(ntop<TOPK){ topE[ntop]=E; memcpy(topSeq[ntop],s,sizeof(int)*(N+1)); strncpy(topTag[ntop],tag,95); ntop++; }
  else {
    int w=0; for(int i=1;i<TOPK;i++) if(topE[i]>topE[w]) w=i;
    if(E>=topE[w]) return;
    topE[w]=E; memcpy(topSeq[w],s,sizeof(int)*(N+1)); strncpy(topTag[w],tag,95);
  }
}

int main(int argc,char**argv){
  int Pmax = (argc>1)?atoi(argv[1]):1500;
  for(int p=179;p<=Pmax;p++){
    if(!isprime(p)) continue;
    for(int zs=-1;zs<=1;zs+=2){
      int cyc[4096];
      for(int j=0;j<p;j++){ int v=chi(j,p); cyc[j]= (v==0)?zs:v; }
      for(int s0=0;s0<p;s0++){
        for(int i=1;i<=N;i++){ a[i]=cyc[(s0+i-1)%p]; }
        char tag[96]; snprintf(tag,96,"leg p=%d z=%d s=%d",p,zs,s0);
        offer(a,tag);
      }
    }
  }
  /* m-sequences lengths 255,511,1023 */
  int lens[4]={255,511,1023,2047};
  unsigned int taps[4][6]={{0x8E,0xB8,0x00,0,0,0},{0x108,0x1B0,0,0,0,0},{0x240,0x600,0x00,0,0,0},{0x804,0xC00,0,0,0,0}};
  for(int li=0;li<4;li++){
    int len=lens[li];
    for(int ti=0;ti<6;ti++){
      unsigned int tap=taps[li][ti]; if(!tap) continue;
      unsigned int state=1;
      int cyc[4096];
      int per=0;
      for(int t=0;t<len;t++){
        cyc[t]=(state&1)?1:-1;
        unsigned int fb=__builtin_parity(state&tap);
        state=((state>>1)|(fb<<( (li==0)?7: (li==1)?8: (li==2)?9:10 )))&((1u<<((li==0)?8:(li==1)?9:(li==2)?10:11))-1);
        per++;
      }
      for(int s0=0;s0<len;s0++){
        for(int i=1;i<=N;i++) a[i]=cyc[(s0+i-1)%len];
        char tag[96]; snprintf(tag,96,"mseq len=%d tap=%u s=%d",len,tap,s0);
        offer(a,tag);
      }
    }
  }
  /* report */
  int idx[TOPK]; for(int i=0;i<ntop;i++) idx[i]=i;
  for(int i=0;i<ntop;i++) for(int j=i+1;j<ntop;j++) if(topE[idx[j]]<topE[idx[i]]){int t=idx[i];idx[i]=idx[j];idx[j]=t;}
  for(int r=0;r<ntop;r++){
    int i=idx[r];
    printf("%d E=%ld F=%.3f tag=%s\n",r,topE[i],31684.0/(2.0*topE[i]),topTag[i]);
    char fn[64]; snprintf(fn,64,"seed_top%d.txt",r);
    FILE*f=fopen(fn,"w"); for(int q=1;q<=N;q++) fputc(topSeq[i][q]>0?'+':'-',f); fputc('\n',f); fclose(f);
  }
  printf("evals=%ld\n",evals);
  return 0;
}
