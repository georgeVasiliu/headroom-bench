s=open('search.c').read()
old_start=s.index("/* fast all-neighborhood scan")
old_end=s.index("static void save(void)")
new='''/* fast all-neighborhood scan: dEs[i] = delta for flipping i */
static int32_t S[NN], Md[NN], LOv[NN], N1v[NN];
static void scan(int32_t *dEs){
    int i,k,lim;
    for(i=0;i<NN;i++){ S[i]=0; Md[i]=0; }
    const int8_t*ap=a;
    for(k=1;k<NN;k+=2){
        int32_t ck=C[k];
        lim=NN-k;
        for(i=0;i<lim;i++){
            S[i]  +=(int32_t)ap[i+k]*ck;
            S[i+k]+=(int32_t)ap[i]*ck;
        }
    }
    for(k=2;k<NN;k+=2){
        int32_t ck=C[k];
        int half=k>>1;
        lim=NN-k;
        for(i=0;i<lim;i++){
            S[i]  +=(int32_t)ap[i+k]*ck;
            S[i+k]+=(int32_t)ap[i]*ck;
            Md[i+half]+=(int32_t)ap[i]*(int32_t)ap[i+k];
        }
    }
    for(i=0;i<NN;i++){
        dEs[i] = -4*(int32_t)ap[i]*S[i] + 4*N1v[i] + 8*LOv[i] + 8*Md[i];
    }
}
'''
s=s[:old_start]+new+s[old_end:]
s=s.replace('''        fullE();
        int32_t sc[NN];''','''        fullE();
        for(int i=0;i<NN;i++){ LOv[i]= i<N1-i? i : N1-i; N1v[i]= 2*i-N1; if(N1v[i]<0) N1v[i]=-N1v[i]; }
        int32_t sc[NN];''')
open('search.c','w').write(s)
