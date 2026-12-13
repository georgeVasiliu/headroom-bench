#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int n,V; int ntri;
int *t0,*t1,*t2; // triple vertices sorted
int *poff, *plist; // per max-vertex pairs
int S[64]; int cur,best; int bestS[64];
void dfs(int pos){
  if(cur + (V-pos) <= best) return;
  if(pos==V){ if(cur>best){best=cur;memcpy(bestS,S,sizeof(int)*V);} return; }
  int ok=1;
  for(int i=poff[pos];i<poff[pos+1];i++){ if(S[plist[2*i]]&&S[plist[2*i+1]]){ok=0;break;} }
  if(ok){S[pos]=1;cur++;dfs(pos+1);cur--;S[pos]=0;}
  S[pos]=0;dfs(pos+1);
}
int main(int argc,char**argv){
  n=atoi(argv[1]); V=n*n;
  int cap=V*V*V/2+10; t0=malloc(4*cap);t1=malloc(4*cap);t2=malloc(4*cap);ntri=0;
  static char seen[64*64*64]; memset(seen,0,sizeof seen);
  for(int p=0;p<V;p++)for(int q=0;q<V;q++){ if(p==q)continue;
    int px=p%n,py=p/n,qx=q%n,qy=q/n;
    int sx=px+2*qx,sy=py+2*qy;
    if(sx%3||sy%3)continue;
    int r=(sy/3)*n+sx/3;
    int a=p,b=q,c=r;
    if(a>b){int t=a;a=b;b=t;} if(b>c){int t=b;b=c;c=t;} if(a>b){int t=a;a=b;b=t;}
    int key=a*V*V+b*V+c;
    if(seen[key])continue; seen[key]=1;
    t0[ntri]=a;t1[ntri]=b;t2[ntri]=c;ntri++;
  }
  printf("n=%d triples=%d\n",n,ntri);
  poff=calloc(V+1,sizeof(int));
  for(int i=0;i<ntri;i++)poff[t2[i]+1]++;
  for(int v=0;v<V;v++)poff[v+1]+=poff[v];
  plist=malloc(sizeof(int)*2*ntri);
  int *fill=calloc(V,sizeof(int));
  for(int i=0;i<ntri;i++){int v=t2[i];int k=poff[v]+fill[v]++;plist[2*k]=t0[i];plist[2*k+1]=t1[i];}
  best=0;cur=0;memset(S,0,sizeof S);
  clock_t st=clock();
  dfs(0);
  printf("n=%d EXACT best=%d time=%.2f\n",n,best,(double)(clock()-st)/CLOCKS_PER_SEC);
  printf("pts:"); for(int i=0;i<V;i++)if(bestS[i])printf(" (%d,%d)",i%n,i/n); printf("\n");
  return 0;
}
