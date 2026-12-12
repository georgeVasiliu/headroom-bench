s=open('sa.c').read()
# add fresh-total check inside both branches
s=s.replace('''      long newc=contrib_rows(rows,2);
      long d=newc-oldc;''','''      long newc=contrib_rows(rows,2);
      long d=newc-oldc;
      { int sv=total; recompute_all(); long fr=total-(sv); total=sv; if(fr!=d) printf("D2 it=%ld r=%d s=%d ns=%d d=%ld fresh=%ld\\n",it,r,s,ns,d,fr); }''')
s=s.replace('''      long newc=contrib_rows(rows,3);
      long d=newc-oldc;''','''      long newc=contrib_rows(rows,3);
      long d=newc-oldc;
      { int sv=total; recompute_all(); long fr=total-(sv); total=sv; if(fr!=d) printf("D3 it=%ld no=%d d=%ld fresh=%ld\\n",it,no,d,fr); }''')
s=s.replace('if((it&1023)==0){','if(0){')
open('sa3.c','w').write(s)
