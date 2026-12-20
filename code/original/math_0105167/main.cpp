#include "stdafx.h"
#include "absalg.h"
#include "iostream.h"

void main()
{
    try
    {
        int m=1000;
        int n=1000;

        HINSTANCE hLib=AfxLoadLibrary("ABSDLL.dll");

        CMatrix a(m,n);
        CVector b(m);

        for(int i=1;i<=m;i++)
        {
           for(int j=1;j<=n;j++)
           {
               a.SetValue(i,j,abs(i-j));
           }
        }
        for(int k=1;k<=m;k++)
            b[k]=k;

        CVector xx(0.0,n);
        if(!iLUaPivotC(a,b,xx,1.0e-7,1.0e-7))
        {
            cout<<("Do you want a least-square solution?\endl");
            char c;
            cin>>c;
            if(c=='y'||c=='y')
               // calling the modules for solving the least-squares problem
            else
               exit(0);
        }
        else
        {
            CVector r;
            r=a*xx-b;
            er=r.Module();
            cout<<("errorbound=%f\n",er);

            AfxFreeLibrary(hLib);
        }
    }
    catch(CErrorException *e)
    {
        AfxMessageBox(e->GetErrorInfo());
        e->Delete();
    }
}
