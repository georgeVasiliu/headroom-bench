#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
static int DX=7,DY=8,DZ=9,N;
static int dim[3];
static inline int vid(int x,int y,int z){return (x*DY+y)*DZ+z;}
static inline void dec(int v,int*c){c[0]=v/(DY*DZ);c[1]=(v/DZ)%DY;c[2]=v%DZ;}
#define MAXN 600
static int nb[3][MAXN][2];
static unsigned long long rngstate=12345;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static int B=600;
static short (*P)[MAXN]; static unsigned char (*IP)[MAXN];
static short (*P2)[MAXN]; static unsigned char (*IP2)[MAXN];
static int ncur;
static int bestlen=0; static int bestpath[MAXN];
static void build(){N=DX*DY*DZ;dim[0]=DX;dim[1]=DY;dim[2]=DZ;for(int v=0;v<N;v++){int c[3];dec(v,c);for(int k=0;k<3;k++){int t=c[k];c[k]=(t+1)%dim[k];nb[k][v][0]=vid(c[0],c[1],c[2]);c[k]=(t-1+dim[k])%dim[k];nb[k][v][1]=vid(c[0],c[1],c[2]);c[k]=t;}}}
static inline int freeOk(unsigned char*ip,int v,int prev){
 if(ip[v])return 0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u!=prev&&ip[u])return 0;}
 return 1;
}
static int onwards(unsigned char*ip,int v){
 int cnt=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(freeOk(ip,u,v))cnt++;}
 return cnt;
}
static void save(void){
 FILE*f=fopen("/work/c/beambest.txt","w");
 for(int i=0;i<bestlen;i++){int c[3];dec(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
 fclose(f);
}
int main(int argc,char**argv){
 DX=atoi(argv[1]);DY=atoi(argv[2]);DZ=atoi(argv[3]);
 double tlimit=atof(argv[4]); B=atoi(argv[5]); rngstate=strtoull(argv[6],0,10);
 int mode=argc>7?atoi(argv[7]):0;
 build();
 P=malloc(sizeof(short)*6*B*MAXN); IP=malloc(6*B*MAXN);
 P2=malloc(sizeof(short)*6*B*MAXN); IP2=malloc(6*B*MAXN);
 clock_t t0=clock();
 long runs=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  runs++;
  /* init: B random starts */
  ncur=0;
  for(int b=0;b<B;b++){ int v=rnd()%N; memset(IP[b],0,N); P[b][0]=v; IP[b][v]=1; ncur++; }
  int len=1;
  while(ncur>0){
   /* expand */
   int nc=0; static int score[8*4000]; static int srcs[8*4000];
   int cap=B*6;
   for(int b=0;b<ncur;b++){
    int v=P[b][len-1], prev=(len>1)?P[b][len-2]:-1;
    for(int k=0;k<3;k++)for(int e=0;e<2;e++){
     int u=nb[k][v][e];
     if(!freeOk(IP[b],u,v))continue;
     /* create child */
     memcpy(P2[nc],P[b],sizeof(short)*len); P2[nc][len]=u;
     memcpy(IP2[nc],IP[b],N); IP2[nc][u]=1;
     int on=onwards(IP2[nc],u);
     int s;
     if(mode==0) s= -on*256 + (int)(rnd()%256);
     else if(mode==1) s= on*256 + (int)(rnd()%256);
     else s= (int)(rnd()%100000);
     score[nc]=s; srcs[nc]=nc; nc++;
     if(nc>=cap) break;
    }
    if(nc>=cap)break;
   }
   if(nc==0){ncur=0;break;}
   /* select top B by score */
   int keep = nc<B?nc:B;
   for(int i=0;i<keep;i++){int bi=i;for(int j=i+1;j<nc;j++)if(score[j]>score[bi])bi=j;
     if(bi!=i){int ts=score[i];score[i]=score[bi];score[bi]=ts;
       short tmp[MAXN]; memcpy(tmp,P2[i],sizeof(short)*MAXN); memcpy(P2[i],P2[bi],sizeof(short)*MAXN); memcpy(P2[bi],tmp,sizeof(short)*MAXN);
       unsigned char tb[MAXN]; memcpy(tb,IP2[i],MAXN); memcpy(IP2[i],IP2[bi],MAXN); memcpy(IP2[bi],tb,MAXN);}
   }
   ncur=keep; len++;
   /* swap */
   { short (*tp)[MAXN]=P; P=P2; P2=tp; unsigned char (*tq)[MAXN]=IP; IP=IP2; IP2=tq; }
   if(len>bestlen){ bestlen=len; memcpy(bestpath,P[0],sizeof(short)*len); save(); }
  }
 }
 fprintf(stderr,"runs=%ld best=%d\n",runs,bestlen);
 printf("best=%d\n",bestlen);
 return 0;
}
