#include "math_ode.h"
#include "obs.h"
#include "utils.h"
#include <iostream>
#include <fstream>

namespace dust{

JTcloud::JTcloud(double _Rc, double _phic, double _z0, double _norm,const std::string& fname) :
    Rc(_Rc), phic(_phic), z0(_z0), norm(_norm) {
	if(phic>M_PI) phic-=2*M_PI;//move dscontinuity to M_PI
	std::ifstream ifile(fname);
	size_t ny,nx;
	double Q,amax,Xmax,Ymax;
	std::string buffer;
	int linenum=0;
	std::vector<std::string> fields;
	std::vector<double> xs,ys;
	math::Matrix<double> array;
	double fac;
	int indexi=0;
	int indexj=0;
	bool keepGoing=true;
	while(std::getline(ifile,buffer)&&keepGoing){
		if(!buffer.empty()&&utils::isComment(buffer[0]))continue;
		fields = utils::splitString(buffer, "#;, \t");
		if(linenum==0){
			ny=utils::toInt(fields[0]);
			nx=utils::toInt(fields[1]);
			Q=utils::toDouble(fields[2]);
			Xmax=utils::toDouble(fields[3]);
			Ymax=utils::toDouble(fields[4]);
			amax=utils::toDouble(fields[5]);
			array=math::Matrix<double>(nx,ny);
			for(int i=0;i<nx;i++) xs.push_back(Xmax*(2*i/(float)(nx-1)-1));
			for(int i=0;i<ny;i++) ys.push_back(Ymax*(2*i/(float)(nx-1)-1));
			fac=norm/amax;
		}
		else{
			for(int i=0;i<fields.size();i++){
				double x=utils::toDouble(fields[i]);
				array(indexi,indexj)=fac*x;
				if(std::isnan(array(indexi,indexj)))
					printf("error NAN in %s\n",fname.c_str());
				indexi++;
				if(indexi>=nx){
					indexj++;
					indexi=0;
					if(indexj>=ny){
						keepGoing=false;
						break;
					}
				}
			}
		}
		linenum++;
	}
	vals=math::LinearInterpolator2d(xs,ys,array);
}

double JTcloud::dens(const coord::PosCyl& Rzphi) const{
	double phi=Rzphi.phi;
	if(fabs(phic)>0.5*M_PI && phi<0) phi+=2*M_PI;
	double x=(Rzphi.R/Rc-1), y=(phi-phic);//assume clockwise rotation
	if(fabs(x)>vals.xmax() || fabs(y)>vals.ymax()) return 0;
	return vals.value(x,y)*.5/z0*exp(-fabs(Rzphi.z)/z0);
}

double BaseDustModel::dens(const coord::PosCyl& p) const{
	if(ptr)
		return rho0 * ptr->density(p);
	else
		return rho0 * exp(-p.R/Rd-fabs(p.z-Zw(p))/zd);
}

double dustModel::dens(const coord::PosCyl& p) const{
	double log_rho=log(BaseDens(p));
	if(bl!=NULL){//add bubbles
		for(size_t i = 0; i < bl->size(); i++)
			log_rho += (*bl)[i].dens(p);
	}
	if(sp!=NULL){//ass spirals
		for(size_t i = 0; i < sp->size(); i++)
			log_rho += (*sp)[i].dens(p);
	}
	if(cl!=NULL){//add clouds
		for(size_t i = 0; i < cl->size(); i++)
			log_rho += (*cl)[i].dens(p);
	}
	return exp(log_rho);
}

}//namespace dust