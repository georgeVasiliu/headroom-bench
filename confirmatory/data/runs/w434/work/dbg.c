#include <stdio.h>
#include <string.h>
int nbr[504][6]; int cnt[504]; char inp[504];
int buf[4096]; int s,e;
static unsigned long long rs=12345;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
void addv0(int v,int af){ inp[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; if(af){s--;buf[s]=v;} else {e++;buf[e]=v;} }
int check(void){ int pos[504]; for(int i=0;i<504;i++)pos[i]=-1; int n=e-s+1;
 for(int i=0;i<n;i++){int v=buf[s+i]; if(pos[v]>=0)return 0; pos[v]=i;}
 for(int i=0;i<n;i++) for(int k=0;k<6;k++){int w=nbr[buf[s+i]][k]; int j=pos[w]; if(j>=0&&j!=i-1&&j!=i+1)return 0;}
 return 1;}
int main(){
 for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
   int v=(x*8+y)*9+z,t=0;
   int xx[6]={(x+1)%7,(x+6)%7,x,x,x,x};
   int yy[6]={y,y,(y+1)%8,(y+7)%8,y,y};
   int zz[6]={z,z,z,z,(z+1)%9,(z+8)%9};
   for(int k=0;k<6;k++) nbr[v][t++]=(xx[k]*8+yy[k])*9+zz[k];
 }
 // check nbr distinct
 for(int v=0;v<504;v++) for(int a=0;a<6;a++) for(int b=a+1;b<6;b++) if(nbr[v][a]==nbr[v][b]) printf("dup nbr %d\n",v);
 s=e=2048; memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
 int st=200; addv0(st,0);
 for(;;){
   int cf[6],nf=0,cb[6],nb2=0; int f=buf[s],b2=buf[e];
   for(int k=0;k<6;k++){int w=nbr[f][k]; if(!inp[w]&&cnt[w]==1) cf[nf++]=w;}
   for(int k=0;k<6;k++){int w=nbr[b2][k]; if(!inp[w]&&cnt[w]==1) cb[nb2++]=w;}
   if(nf==0&&nb2==0) break;
   int front; if(nf>0&&nb2>0) front=rnd()&1; else front=(nf>0);
   int *c=front?cf:cb; int n=front?nf:nb2;
   int pick=c[rndi(n)];
   addv0(pick,front);
   if(!check()){ printf("BAD after len=%d add %d front=%d cnt=%d inp=%d\n",e-s+1,pick,front,cnt[pick],inp[pick]); 
     for(int i=0;i<e-s+1;i++) printf("%d ",buf[s+i]); printf("\n"); return 0;}
 }
 printf("ok len=%d\n",e-s+1); return 0;
}
