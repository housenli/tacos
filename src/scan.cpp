#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

namespace {
// R's colMeans/rowSums/sum use extended precision accumulation. Keep the
// order of operations (means, difference, scaling) used in R/score.R.
struct Statistics {
  NumericMatrix a, b;
  bool quadratic, copies;
  std::vector<double> anorm, bnorm;
  Statistics(NumericMatrix A, NumericMatrix B, bool q, bool c) :
    a(A), b(B), quadratic(q), copies(c) {
    if (q) { anorm = norms(a); if (c) bnorm = norms(b); }
  }
  static std::vector<double> norms(const NumericMatrix& z) {
    std::vector<double> out(z.nrow());
    for (int i=0; i<z.nrow(); ++i) {
      long double sum=0;
      for (int j=0; j<z.ncol(); ++j) { double v=z(i,j); sum += v*v; }
      out[i]=std::sqrt(static_cast<double>(sum));
      if (!std::isfinite(out[i])) stop("Nonfinite product norm; rescale the inputs.");
    }
    return out;
  }
  std::vector<double> contrast(const NumericMatrix& z, const std::vector<double>& norm,
      int st, int k, int ed, double cap, double factor, int stride, int offset) {
    std::vector<double> v(z.ncol());
    for (int j=0; j<z.ncol(); ++j) {
      long double left=0, right=0;
      for (int i=st; i<ed; ++i) {
        int row=stride*i+offset;
        double x=z(row,j);
        if (quadratic) x *= norm[row]>0 ? std::min(1.0,cap/norm[row]) : 1.0;
        else x=std::copysign(std::min(std::abs(x),cap),x);
        if (i<k) left+=x; else right+=x;
      }
      double lm=static_cast<double>(left/(k-st));
      double rm=static_cast<double>(right/(ed-k));
      v[j]=factor*(rm-lm);
    }
    return v;
  }
  double evaluate(int st, int k, int ed, double cap, double factor,
                  std::vector<double>& v) {
    if (!quadratic || copies) {
      v=contrast(a,anorm,st,k,ed,cap,factor,1,0);
    } else {
      v=contrast(a,anorm,st/2,k/2,ed/2,cap,factor,2,0);
    }
    if (!quadratic) {
      double score=0; for (double x:v) score=std::max(score,std::abs(x));
      return score;
    }
    std::vector<double> w = copies ? contrast(b,bnorm,st,k,ed,cap,factor,1,0) :
      contrast(a,anorm,st/2,k/2,ed/2,cap,factor,2,1);
    long double score=0;
    for (size_t j=0; j<v.size(); ++j) score+=v[j]*w[j];
    return static_cast<double>(score);
  }
};

List grid_scan(NumericMatrix a, NumericMatrix b, IntegerVector grid, int st, int ed,
               double theta, double eps, double er, bool quadratic, bool copies) {
  const int n=a.nrow(), p=a.ncol(), G=grid.size();
  if (!n || !p || !G || st<0 || ed>n || st>=ed) stop("Invalid scan dimensions or empty grid.");
  if (!(eps>0 && eps<=1)) stop("eps must be in (0, 1].");
  if (copies && (b.nrow()!=n || b.ncol()!=p)) stop("Copy dimensions must agree.");
  for (double x:a) if (!std::isfinite(x)) stop("Products must be finite; rescale the inputs.");
  if (copies) for (double x:b) if (!std::isfinite(x)) stop("Products must be finite; rescale the inputs.");
  for (int k:grid) {
    if (k<=st || k>=ed || (quadratic && !copies && (k/2<=st/2 || k/2>=ed/2)))
      stop("Each sample must have observations on both sides of every grid point.");
  }
  Statistics stat(a,b,quadratic,copies);
  bool adaptive=NumericVector::is_na(theta) || std::isnan(theta);
  if (!adaptive && theta<0) stop("trunc.fct must be nonnegative or NA.");
  std::vector<double> levels;
  if (adaptive) {
    double hi=0, lo=R_PosInf;
    auto update=[&](double x) { hi=std::max(hi,x); if(x>0) lo=std::min(lo,x); };
    if (quadratic) {
      for (double x:stat.anorm) update(x);
      if (copies) for (double x:stat.bnorm) update(x);
    } else for (double x:a) update(std::abs(x));
    if (hi==0) hi=lo=1;
    lo /= std::pow(n/4.0,1/(1+eps));
    double count=std::ceil(std::log2(hi/lo));
    if (!std::isfinite(count) || count<0 || count>2048)
      stop("Invalid Lepskii range; rescale the inputs.");
    for (int m=0; m<=count; ++m) levels.push_back(hi*std::pow(2.0,-m));
    if (quadratic && (!std::isfinite(er) || er<=0)) stop("Effective rank must be positive and finite.");
  } else levels.push_back(theta);
  const size_t L=levels.size();
  std::vector<double> scores(L*G), vectors(quadratic ? 0 : L*G*p);
  std::vector<double> f(G), caps(G), v;
  for (int g=0; g<G; ++g) {
    double base=static_cast<double>(grid[g]-st)*(ed-grid[g])/(ed-st);
    caps[g]=std::pow(base,1/(1+eps)); f[g]=std::pow(base,eps/(1+eps));
  }
  size_t selected=0;
  for (size_t m=0; m<L; ++m) {
    checkUserInterrupt();
    for (int g=0; g<G; ++g) {
      scores[m*G+g]=stat.evaluate(st,grid[g],ed,levels[m]*caps[g],f[g],v);
      if (!std::isfinite(scores[m*G+g])) stop("Nonfinite scan score; rescale the inputs.");
      if (!quadratic) std::copy(v.begin(),v.end(),vectors.begin()+(m*G+g)*p);
    }
    bool accept=true;
    if (adaptive) for (size_t r=0; r<=m && accept; ++r) {
      double ar=quadratic ? levels[r]*std::pow(er,(1-eps)/4)*
        std::log(std::max(std::log(static_cast<double>(n)),std::exp(1.0))) : 0;
      for (int g=0; g<G && accept; ++g) {
        if (quadratic) {
          double tr=scores[r*G+g], tm=scores[m*G+g];
          const double Cnst=1/std::sqrt(2.0), cnst=1/std::sqrt(8.0);
          // Keep the division and comparison from the R reference.
          if (std::abs(tr-tm)/(Cnst*ar+cnst*std::sqrt(std::max(tr,0.0)))>Cnst*ar) accept=false;
        } else {
          double dist=0;
          for (int j=0; j<p; ++j) dist=std::max(dist,
            std::abs(vectors[(r*G+g)*p+j]-vectors[(m*G+g)*p+j]));
          if (dist>levels[r]*std::log(p*std::log(static_cast<double>(n)))) accept=false;
        }
      }
    }
    if (accept) selected=m;
  }
  NumericVector profile(G); int best=0;
  for (int g=0; g<G; ++g) {
    profile[g]=scores[selected*G+g];
    if (profile[g]>profile[best]) best=g;
  }
  return List::create(_["location"]=grid[best],_["score"]=profile[best],
    _["truncation.level"]=levels[selected],_["profile"]=profile);
}
NumericMatrix reorder(NumericMatrix a, IntegerMatrix orders, int col) {
  NumericMatrix b(a.nrow(),a.ncol());
  std::vector<bool> seen(a.nrow(),false);
  for (int i=0; i<a.nrow(); ++i) {
    int row=orders(i,col)-1;
    if (row<0 || row>=a.nrow() || seen[row]) stop("Invalid permutation indices.");
    seen[row]=true;
    for (int j=0; j<a.ncol(); ++j) b(i,j)=a(row,j);
  }
  return b;
}
}

// [[Rcpp::export(name = ".scan_grid_cpp")]]
List scan_grid_cpp(NumericMatrix a, IntegerVector grid, int st, int ed,
                   double theta, double eps, double er, bool quadratic,
                   Nullable<NumericMatrix> copy=R_NilValue) {
  bool copies=copy.isNotNull();
  NumericMatrix b=copies ? as<NumericMatrix>(copy) : NumericMatrix(0,0);
  return grid_scan(a,b,grid,st,ed,theta,eps,er,quadratic,copies);
}

// R generates the orders so sample.kind and the historical RNG stream are
// preserved exactly. No R callbacks or RNG calls occur in the scan loop.
// [[Rcpp::export(name = ".scan_permutations_cpp")]]
NumericMatrix scan_permutations_cpp(NumericMatrix a, IntegerVector grid,
    double theta, double eps, double er, std::string method, IntegerMatrix orders,
    Nullable<NumericMatrix> copy=R_NilValue,
    Nullable<IntegerMatrix> copy_orders=R_NilValue,
    Nullable<IntegerVector> qc_grid=R_NilValue) {
  bool joint=method=="TaRo.Scan", copies=copy.isNotNull();
  if (!joint && method!="TaRo.McScan" && method!="TaRo.QcScan") stop("Unknown method.");
  int n=a.nrow(), B=orders.ncol();
  if (orders.nrow()!=n) stop("Permutation dimensions must agree.");
  NumericMatrix z=copies ? as<NumericMatrix>(copy) : NumericMatrix(0,0);
  IntegerMatrix co=copy_orders.isNotNull() ? as<IntegerMatrix>(copy_orders) : IntegerMatrix(0,0);
  if (copies && (z.nrow()!=n || z.ncol()!=a.ncol() || co.nrow()!=n || co.ncol()!=B))
    stop("Copy permutation dimensions must agree.");
  if (joint && qc_grid.isNull()) stop("Joint scan requires a quadratic grid.");
  IntegerVector qg=qc_grid.isNotNull() ? as<IntegerVector>(qc_grid) : IntegerVector(0);
  NumericMatrix out(B,joint ? 2 : 1);
  for (int b=0; b<B; ++b) {
    checkUserInterrupt();
    NumericMatrix A=reorder(a,orders,b), D=copies ? reorder(z,co,b) : NumericMatrix(0,0);
    List mc=grid_scan(A,D,grid,0,n,theta,eps,er,method=="TaRo.QcScan",copies);
    out(b,0)=as<double>(mc["score"]);
    if (joint) {
      NumericMatrix qa=A, qb=D;
      int m=n;
      if (!copies) {
        m=n/2; qa=NumericMatrix(m,a.ncol()); qb=NumericMatrix(m,a.ncol());
        for (int j=0; j<a.ncol(); ++j) for (int i=0; i<m; ++i) {
          qa(i,j)=A(2*i,j); qb(i,j)=A(2*i+1,j);
        }
      }
      List qc=grid_scan(qa,qb,qg,0,m,theta,eps,er,true,true);
      out(b,1)=as<double>(qc["score"]);
    }
  }
  return out;
}
