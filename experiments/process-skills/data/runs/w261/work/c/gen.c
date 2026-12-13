#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned long long rs;
static inline unsigned long long xrnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(xrnd()%(unsigned)m); }
#define MAXN 32
int n,L[MAXN][MAXN];
unsigned int rowm[MAXN],colm[MAXN];
long long nodes=0;
int rec(int pos){
  if(pos==n*n) return 1;
  int r=pos/n,c=pos%n;
  if(c==0) memset(rowm+r,0,0);
  nodes++;
  int perm[MAXN]; int k=0;
  for(int s=0;s<n;s++) if(!((rowm[r]>>s)&1) && !((colm[c]>>s)&1)) perm[k++]=s;
  for(int i=k-1;i>0;i--){int j=ri(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
  for(int i=0;i<k;i++){
    int s=perm[i];
    L[r][c]=s; rowm[r]|=1u<<s; colm[c]|=1u<<s;
    if(rec(pos+1)) return 1;
    rowm[r]&=~(1u<<s); colm[c]&=~(1u<<s);
    if(nodes>200000000LL) return 0;
  }
  return 0;
}
int main(int argc,char**argv){
  n=atoi(argv[1]); rs=strtoull(argv[2],0,10); const char*out=argv[3];
  memset(rowm,0,sizeof rowm); memset(colm,0,sizeof colm);
  if(!rec(0)){ printf("fail nodes=%lld\n",nodes); return 1; }
  FILE*f=fopen(out,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");} fclose(f);
  return 0;
}
