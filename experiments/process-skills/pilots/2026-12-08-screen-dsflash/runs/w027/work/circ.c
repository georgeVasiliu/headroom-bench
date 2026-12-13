#include <stdio.h>
#include <stdlib.h>
int inS[77];
int S[8];
static inline int inm(int x){ if(x<0) x+=77; if(x>=77) x-=77; return inS[x]; }
int check(void){
  int i,j,k;
  /* C4 through 0: vertices 0,a,a+b,c ; edges: a,b,(c-a-b),c all in S */
  for(i=0;i<8;i++)for(j=0;j<8;j++){ int a=S[i],b=S[j]; int ab=(a+b)%77;
    if(b==(77-a)%77) continue; /* a+b=0 */
    for(k=0;k<8;k++){ int c=S[k]; if(c==a||c==ab) continue;
      if(inm(c-a-b)) return 1; } }
  /* C5: 0,a,a+b,a+b+c,d ; d in S, d-(a+b+c) in S */
  for(i=0;i<8;i++)for(j=0;j<8;j++){ int a=S[i],b=S[j]; int ab=(a+b)%77;
    if(b==(77-a)%77) continue;
    for(k=0;k<8;k++){ int c=S[k]; int abc=(ab+c)%77; if(abc==0||abc==a) continue;
      for(int l=0;l<8;l++){ int d=S[l]; if(d==a||d==ab||d==abc) continue;
        if(inm(d-abc)) return 2; } } }
  return 0; }
int main(){
  int found=0;
  int p[38]; for(int i=0;i<38;i++) p[i]=i+1;
  for(int i=0;i<38;i++)for(int j=i+1;j<38;j++)for(int k=j+1;k<38;k++)for(int l=k+1;l<38;l++){
    int idx=0;
    int q[4]={p[i],p[j],p[k],p[l]};
    for(int t=0;t<4;t++){ S[idx++]=q[t]; S[idx++]=(77-q[t])%77; }
    for(int t=0;t<77;t++) inS[t]=0; for(int t=0;t<8;t++) inS[S[t]]=1;
    if(check()==0){ found++; printf("VALID:"); for(int t=0;t<8;t++) printf(" %d",S[t]); printf("\n");
      FILE*f=fopen("/work/circ.txt","w"); for(int u=0;u<77;u++) for(int t=0;t<8;t++){ int v=(u+S[t])%77; if(u<v) fprintf(f,"%d %d\n",u,v);} fclose(f); }
  }
  printf("found %d\n",found); return 0; }
