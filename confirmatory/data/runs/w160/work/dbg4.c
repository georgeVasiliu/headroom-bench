#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NV 504
static int nb[NV][6];
static int p[NV],pos[NV],m;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static int idx(int x,int y,int z){return x*72+y*9+z;}
static void build(void){int x,y,z;for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){int v=idx(x,y,z),k=0;
nb[v][k++]=idx((x+1)%7,y,z);nb[v][k++]=idx((x+6)%7,y,z);nb[v][k++]=idx(x,(y+1)%8,z);
nb[v][k++]=idx(x,(y+7)%8,z);nb[v][k++]=idx(x,y,(z+1)%9);nb[v][k++]=idx(x,y,(z+8)%9);}}
static int bad(void){
  int i,k;
  for(i=0;i<m;i++) if(pos[p[i]]!=i) return 1000+i;
  for(i=0;i<m;i++)for(k=0;k<6;k++){int u=nb[p[i]][k];int q=pos[u];if(q>=0&&abs(q-i)!=1)return i;}
  return -1;
}
int main(void){
  build();
  memset(pos,-1,sizeof pos);
  int v=rnd()%NV; p[0]=v;pos[v]=0;m=1;
  for(long long it=0;it<300000;it++){
    int t=p[m-1],app[6],apn=0,ins[6],insj[6],isn=0,i,k;
    for(i=0;i<6;i++){
      int w=nb[t][i]; if(pos[w]>=0)continue;
      int c=0,j=-1;
      for(k=0;k<6;k++){int u=nb[w][k];if(pos[u]>=0){c++;if(u!=t)j=pos[u];}}
      if(c==1)app[apn++]=w; else if(c==2){ins[isn]=w;insj[isn]=j;isn++;}
    }
    int b0=bad();
    if(b0>=0){printf("it=%lld BEFORE move bad=%d\n",it,b0);return 1;}
    if(apn>0){int w=app[rnd()%apn];p[m]=w;pos[w]=m;m++;}
    else if(isn>0){int q=rnd()%isn,w=ins[q],j=insj[q];
      int a=j+1,b=m-1;while(a<b){int tmp=p[a];p[a]=p[b];p[b]=tmp;a++;b--;}
      for(k=m-1;k>=j+1;k--)p[k+1]=p[k];
      p[j+1]=w; for(k=j+1;k<=m;k++)pos[p[k]]=k; m++;
      int b1=bad(); if(b1>=0){printf("it=%lld INSERT bad=%d w=%d j=%d m=%d\n",it,b1,w,j,m);return 1;}
    }
    else{
      int r=rnd()%3;
      if(r==0){int a=0,b=m-1;while(a<b){int tmp=p[a];p[a]=p[b];p[b]=tmp;pos[p[a]]=a;pos[p[b]]=b;a++;b--;} if(a==b)pos[p[a]]=a;}
      else{
        if(r==1){int a=0,b=m-1;while(a<b){int tmp=p[a];p[a]=p[b];p[b]=tmp;pos[p[a]]=a;pos[p[b]]=b;a++;b--;} if(a==b)pos[p[a]]=a;}
        int tt=p[m-1];int w=nb[tt][rnd()%6];int j=pos[w];
        if(!(j<0||j==m-2)){int a=j+1,b=m-1;while(a<b){int tmp=p[a];p[a]=p[b];p[b]=tmp;a++;b--;}for(a=j+1;a<m;a++)pos[p[a]]=a;}
      }
      int b2=bad(); if(b2>=0){printf("it=%lld STUCK bad=%d r=%d m=%d\n",it,b2,r,m);return 1;}
    }
  }
  printf("m=%d OK\n",m);
  return 0;
}
