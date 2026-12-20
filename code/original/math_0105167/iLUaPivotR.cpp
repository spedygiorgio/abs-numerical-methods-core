function BOOL iLUaPivotR(CMatrix &m_A, CVector &v_b, CVector &v_x, double ep1,
                         double ep2)
   // iLUPivotC determines the solution of the linear systems Ax=b (A with
   // dimension  m times n,  m <= n ) using implicit LU algorithm with column pivoting
   // and explicit column interchanges
   // the type of return value of function is BOOLÂ£Â¬true if system has a solution
   // otherwise the return value is false
// m_A  = an object of CMatrix class, denote coefficient matrix
// v_b  = an object of CVector class, denote right hand-side vector
// v_x  = an object of CVector class, denote solution vector  (using reference
//        operator to output the solution vector)
// ep1  = double type value of dependency control parameter
// ep2  = double type value of residual control parameter

{
   try
   {
      CVector v_x1;
      // declare an object of CVector class
      v_x1=v_x;

      CVector v_s;
   // declare an object of CVector class, denotes the vector si=Hiai
   double r;
   // declare a double precision number, ri=ai'xi-bi
      CMatrix m_H(1.0,m_A.m_cols);
      // declare an object of CMatrix class, denotes the Abaffian matrix, the
      // initial matrix is unit matrix
      int ki;
      // declare an integer number, denotes the ordering of pivot
      double d;
      int iflag=0;
      int i=1;

      // iteration
      while(i<=m_A.m_rows)
      {
         // pivoting
         double mpt=0
         d=-1;
         for(int j2=i;j2<=m_A.m_rows;j2++)
         {
            mpt=Dot(m_H.GetRow(i),m_A.GetRow(j2));
            if(d<fabs(mpt))
         {
             d=fabs(mpt);
             ki=j2;
         }
      }
      if(ki!=i)
   // swap i-th row and ki-th row of A
   // swap i-th component and ki-th component of xi and si
      // save ordering of pivot in Index
      {
         m_A=m_A.SwapRow(ki,i);
         v_x=v_x.SwapElement(ki,i);
         v_b=v_b.SwapElement(ki,i);
      }
      mpt=Dot(m_H.GetRow(i),m_A.GetRow(i));
   // compute si=Hiai
      if(i==1)
         v_s=m_A.GetRow(i).Trans();
      else
      {
         v_s[i-1]=0.0;
         for(int i1=i;i1<=m_A.m_cols;i1++)
         {
            double sum1=0.0;
            for(int j1=1;j1<i;j1++)
               sum1=sum1+m_H.GetValue(i1,j1)*m_A.GetValue(i,j1);
            v_s[i1]=sum1+m_A.GetValue(i,i1);
         }
      }

      r=Dot(m_A.GetRow(i),v_x1)-v_b[i];
      if(fabs(mpt)<=ep1)
      {
         if(fabs(r)<=ep2)
   // i-th row is linearly dependent with first i-1 rows
         {
            iflag=iflag+1;
            i=i+1;
         }
         else
         // system is incompatible
         {
            iflag=-i;
            AfxMessageBox("No Solution");
            break;
         }
      }
      else
      {
   // update solution si
         double temp=0;
         temp=r/mpt;
         for(int i2=1;i2<=i;i2++)
            v_x1[i2]=v_x1[i2]-temp*m_H.GetValue(i,i2);
   // update projection matrix Hi
           if(i<m_A.m_cols)
           {
              for(int i3=i+1;i3<=m_A.m_cols;i3++)
              {
                 for(int j3=1;j3<=i;j3++)
                 {
                    double tt;
                    tt=(v_s[i3]*m_H.GetValue(i,j3))/mpt;
                    tt=m_H.GetValue(i3,j3)-tt;

                    m_H.SetValue(i3,j3,tt);
                 }
              }
              for(i3=1;i3<=i;i3++)
                 m_H.SetValue(i,i3,0.0);
            }
            i++;
         }
      }
      if(iflag>=0)
      {
         v_x=v_x1;
         return(true);
      }
      else
         return(false);
   }
   catch(CErrorException *e)
   {
      AfxMessageBox(e->GetErrorInfo());
      e->Delete();
      exit(1);
   }
}
