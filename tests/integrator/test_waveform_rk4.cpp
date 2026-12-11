// SPDX-License-Identifier: GPL-3.0-only
#include "core/config/types/FieldProviderModel.h"
#include "core/config/types/FieldIntervalModel.h"
#include "core/integrator/boundaries/CylindricalAbsorptionStep.h"
#include "core/physics/forces/ElectricFieldForce.h"
#include "fieldsolver/utils/CompositeFieldProvider.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <set>
#include <map>
#include <array>
#include "core/integrator/SimulationEngine.h"
#include "core/integrator/strategies/RK45Strategy.h"
#include <filesystem>
#include <chrono>
using namespace ICARION;
using namespace ICARION::timefield;
namespace {
FieldArray uniform() {
 FieldArray a;a.nx=a.ny=a.nz=2;a.xs=a.ys=a.zs={-1,1};
 a.Ex.assign(8,0);a.Ey.assign(8,0);a.Ez.assign(8,1000);a.phi.assign(8,0);a.valid_mask.assign(8,1);
 for(std::size_t x=0;x<2;++x)for(std::size_t y=0;y<2;++y)for(std::size_t z=0;z<2;++z)a.phi[field_array_index(x,y,z,2,2)]=-1000*a.zs[z];
 return a;
}
FieldArrayTermRuntime term(const FieldArray& a,double f,double duty,double phase=0) {
 FieldArrayTermRuntime t;t.field_array=&a;t.kind=config::FieldsConfig::FieldArrayTerm::ScaleKind::TWIMS;
 t.twims_frequency_Hz=f;t.twims_wavelength_m=.01;t.twims_amplitude_V=10;t.twims_offset_V=2;t.twims_duty_cycle=duty;t.twims_phase_rad=phase;t.twims_waveform=config::FieldsConfig::FieldArrayTerm::TwimsWaveformKind::AsymmetricSquare;return t;
}
core::IonEnsemble initial(double z=.005,double vz=0) {
 IonState s;s.pos={0,0,z};s.vel={0,0,vz};s.mass_kg=s.ion_charge_C=1;s.active=s.born=true;return core::IonEnsemble::from_legacy({s});
}
}
TEST_CASE("Square clock has explicit cycle/edge side identity without nudges","[waveform]") {
 for(double f:{17003.,30000.,41321.})for(double duty:{.125,.25,.37,.75})for(double phase:{-.625,0.,.13}) {
  SquareClock c(f,phase,duty);double t=0;int count=0;
  while(auto e=c.next(t)) {
   if(e->time_s>.005)break;
   REQUIRE(e->time_s>t);
   REQUIRE(c.high(e->time_s,Side::Right)==(e->edge==Edge::Rising));
   REQUIRE(c.high(e->time_s,Side::Left)==(e->edge==Edge::Falling));
   REQUIRE(c.high(std::nextafter(e->time_s,-INFINITY),Side::Right)==c.high(e->time_s,Side::Left));
   REQUIRE(c.high(std::nextafter(e->time_s,INFINITY),Side::Left)==c.high(e->time_s,Side::Right));
   REQUIRE(c.next(e->time_s)->time_s>e->time_s);t=e->time_s;REQUIRE(++count<1000);
  }
  REQUIRE(count>100);
 }
 REQUIRE_FALSE(SquareClock(1000,0,0).next(0));
 REQUIRE_FALSE(SquareClock(1000,0,1).next(0));
 REQUIRE_THROWS(SquareClock(0,0,.5));
 REQUIRE_THROWS(SquareClock(1,0,.5).next(INFINITY));
}
TEST_CASE("Coincident and adjacent representable transitions retain both term limits","[waveform]") {
 SquareClock a(1,0,.5),same(1,0,.5),neighbor(1,-std::nextafter(1.,INFINITY),.5);
 REQUIRE(a.next(.75)->time_s==same.next(.75)->time_s);
 REQUIRE(neighbor.next(.75)->time_s==std::nextafter(a.next(.75)->time_s,INFINITY));
 REQUIRE(a.high(1.,Side::Left)==false);REQUIRE(a.high(1.,Side::Right)==true);
 REQUIRE(neighbor.high(1.,Side::Right)==false);
 REQUIRE(neighbor.high(std::nextafter(1.,INFINITY),Side::Right)==true);
}
TEST_CASE("Composite square terms and interval RK4 reproduce exact manufactured pieces","[waveform]") {
 for(double dt:{23e-9,20e-9,10e-9,5e-9,2.5e-9}) {
  auto a=uniform();config::DomainConfig dom;dom.geometry.radius_m=1;dom.geometry.length_m=1;
  auto t=term(a,30000,.25);auto provider=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{t},&dom);config::FieldProviderModel model(provider);
  physics::ForceRegistry registry(dom);registry.add_force(std::make_unique<physics::ElectricFieldForce>(provider));integrator::RK4Strategy rk;auto ions=initial();double time=0;
  // Independent piecewise analytical reference at T/4 and T, not clock iteration.
  auto exact=[&](double end){double z=.005,v=0,T=1./30000.;for(int k=0;k<3;++k)for(auto interval:{std::pair{k*T,k*T+T/4},std::pair{k*T+T/4,(k+1)*T}}){double hi=std::min(end,interval.second);if(hi>interval.first){double h=hi-interval.first,acc=interval.first==k*T?12000:-8000;z+=v*h+.5*acc*h*h;v+=acc*h;}}return std::pair{z,v};};
  while(time<100e-6) {
   auto e=model.next_discontinuity(time);double end=std::min(time+dt,100e-6);if(e)end=std::min(end,*e);
   REQUIRE(end>time);config::FieldIntervalModel interval(model,time,end);registry.set_field_model(&interval);rk.step(ions,0,time,end-time,registry);registry.set_field_model(&model);time=end;
  }
  auto ref=exact(100e-6);REQUIRE(std::abs(ions.get_pos(0).z-ref.first)<1e-14);REQUIRE(std::abs(ions.get_vel(0).z-ref.second)<1e-10);
 }
}
TEST_CASE("Multiple configured phases and duties superpose with explicit limits","[waveform]") {
 auto a=uniform();config::DomainConfig dom;auto t1=term(a,17003,.37,.13),t2=term(a,23011,.61,-.93),t3=t1;t3.twims_amplitude_V=3;
 auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{t1,t2,t3},&dom);
 double t=0;int count=0;
 while(auto e=p->next_discontinuity(t)) {
  if(*e>.005)break;
  for(auto side:{Side::Left,Side::Right}) {
   double expected=0;
   for(auto q:{t1,t2,t3})expected+=1000*(q.twims_offset_V+(field_array_square_clock(q)->high(*e,side)?q.twims_amplitude_V:-q.twims_amplitude_V));
   REQUIRE(p->get_E_for_trajectory_sided({0,0,0},*e,0,side).z==Catch::Approx(expected));
  }
  t=*e;REQUIRE(++count<1000);
 }
 REQUIRE(count>100);
}
TEST_CASE("Smooth fields retain identical RK4 numerical states with interval context","[waveform]") {
 auto a=uniform();config::DomainConfig dom;dom.fields.rf.voltage_V.constant_value=1;auto termRF=term(a,30000,.25);termRF.kind=config::FieldsConfig::FieldArrayTerm::ScaleKind::RF;termRF.frequency_Hz=2e6;
 auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{termRF},&dom);config::FieldProviderModel model(p);REQUIRE_FALSE(model.next_discontinuity(0));
 config::FieldIntervalModel smooth_interval(model,0,20e-9);REQUIRE(smooth_interval.integration_interval_end()==20e-9);
 physics::ForceRegistry reg(dom);reg.add_force(std::make_unique<physics::ElectricFieldForce>(p));integrator::RK4Strategy rk;auto x=initial(),y=initial();
 for(int k=0;k<5000;++k){double t=k*20e-9;reg.set_field_model(&model);rk.step(x,0,t,20e-9,reg);config::FieldIntervalModel interval(model,t,t+20e-9);reg.set_field_model(&interval);rk.step(y,0,t,20e-9,reg);REQUIRE(x.get_pos(0).z==y.get_pos(0).z);REQUIRE(x.get_vel(0).z==y.get_vel(0).z);}
 reg.set_field_model(&model);
}
TEST_CASE("Contact and rejected stages preserve support errors at waveform endpoints","[waveform]") {
 auto a=uniform();config::DomainConfig dom;dom.geometry.radius_m=.004;dom.geometry.length_m=.0050001;
 auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{term(a,30000,.25)},&dom);config::FieldProviderModel model(p);double end=*model.next_discontinuity(0);config::FieldIntervalModel interval(model,0,end);physics::ForceRegistry reg(dom);reg.set_field_model(&interval);reg.add_force(std::make_unique<physics::ElectricFieldForce>(p));integrator::RK4Strategy rk;auto ions=initial();
 auto result=integrator::step_absorbing_cylinder(rk,ions,0,0,end,reg,dom);
 REQUIRE(result.absorbed);REQUIRE(result.elapsed_s<end);REQUIRE(ions.get_pos(0).z==dom.geometry.length_m);
 auto fresh=initial();auto pos=fresh.get_pos(0),vel=fresh.get_vel(0);
 REQUIRE_FALSE(rk.step_checked(fresh,0,0,end,reg,[](auto q){return q.z<=.00500001;}));REQUIRE(fresh.get_pos(0).z==pos.z);REQUIRE(fresh.get_vel(0).z==vel.z);
 a.valid_mask.assign(8,0);a.Ex.assign(8,NAN);a.Ey.assign(8,NAN);a.Ez.assign(8,NAN);a.phi.assign(8,NAN);
 REQUIRE_THROWS(integrator::step_absorbing_cylinder(rk,fresh,0,0,end,reg,dom));REQUIRE(fresh.get_pos(0).z==pos.z);REQUIRE(fresh.get_vel(0).z==vel.z);
}

TEST_CASE("Multiple square phases and duties match independent exact piecewise motion","[waveform]") {
 auto a=uniform();config::DomainConfig dom;
 auto q1=term(a,17003,.37,.13),q2=term(a,23011,.61,-.93);
 std::vector<FieldArrayTermRuntime> terms{q1,q2};
 auto p=std::make_shared<CompositeFieldProvider>(terms,&dom);config::FieldProviderModel model(p);
 physics::ForceRegistry reg(dom);reg.add_force(std::make_unique<physics::ElectricFieldForce>(p));integrator::RK4Strategy rk;auto ions=initial();
 const double horizon=100e-6;std::map<double,std::vector<std::pair<int,bool>>> events;
 for(int i=0;i<2;++i){auto q=terms[i];long double shift=static_cast<long double>(q.twims_phase_rad)/(2.L*std::acos(-1.L));for(int k=-5;k<=10;++k)for(bool falling:{false,true}){double t=static_cast<double>((k+(falling?static_cast<long double>(q.twims_duty_cycle):0.L)-shift)/q.twims_frequency_Hz);events[t].push_back({i,!falling});}}
 std::array<bool,2> high{};for(auto [t,list]:events)if(t<=0)for(auto [i,h]:list)high[i]=h;
 double z=.005,v=0,lo=0;
 for(auto [t,list]:events){if(t<=0)continue;double hi=std::min(t,horizon),h=hi-lo;if(h>0){double acc=0;for(int i=0;i<2;++i)acc+=1000*(terms[i].twims_offset_V+(high[i]?terms[i].twims_amplitude_V:-terms[i].twims_amplitude_V));z+=v*h+.5*acc*h*h;v+=acc*h;lo=hi;}if(t>=horizon)break;for(auto [i,b]:list)high[i]=b;}
 double t=0;
 while(t<horizon){double end=std::min(t+23e-9,horizon);if(auto event=model.next_discontinuity(t))end=std::min(end,*event);REQUIRE(end>t);config::FieldIntervalModel interval(model,t,end);reg.set_field_model(&interval);rk.step(ions,0,t,end-t,reg);reg.set_field_model(&model);t=end;}
 REQUIRE(std::abs(ions.get_pos(0).z-z)<1e-14);REQUIRE(std::abs(ions.get_vel(0).z-v)<1e-10);
}
namespace {
struct IntervalRecorder:physics::ICollisionHandler {
 std::vector<double> durations;
 bool handle_collision(core::IonCollisionData&,double dt,physics::PhysicsRng&,const config::EnvironmentConfig&,physics::CollisionEventDiagnostics*) override {durations.push_back(dt);return false;}
 std::string name()const override{return "IntervalRecorder";}
};
struct TemporaryWaveOutput {
 std::filesystem::path path;
 TemporaryWaveOutput(){path=std::filesystem::temp_directory_path()/("icarion-wave-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));std::filesystem::create_directory(path);}
 ~TemporaryWaveOutput(){std::error_code ec;std::filesystem::remove_all(path,ec);}
};
}
TEST_CASE("Engine event cuts charge actual collision time and restore field ownership","[waveform]") {
 for(bool contact:{false,true}) {
  TemporaryWaveOutput output;config::FullConfig cfg;cfg.simulation.dt_s=23e-9;cfg.simulation.total_time_s=100e-6;cfg.simulation.enable_openmp=false;cfg.simulation.compute_derived();cfg.physics.enable_space_charge=cfg.physics.enable_reactions=false;cfg.physics.collision_model=config::CollisionModel::NoCollisions;cfg.physics.collision_multi_event_mode=true;cfg.physics.collision_max_events_per_step=4;cfg.output.folder=output.path.string();cfg.output.trajectory_file="wave.h5";
  config::DomainConfig dom;dom.instrument=config::Instrument::TWIMS;dom.geometry.radius_m=1;dom.geometry.length_m=contact?.0050001:1.;dom.environment.temperature_K=300;dom.environment.pressure_Pa=300;dom.finalize();cfg.domains.push_back(dom);
  auto a=uniform();auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{term(a,30000,.25)},&cfg.domains[0]);config::FieldProviderModel model(p);auto reg=std::make_shared<physics::ForceRegistry>(cfg.domains[0]);reg->set_field_model(&model);reg->add_force(std::make_unique<physics::ElectricFieldForce>(p));auto recorder=std::make_shared<IntervalRecorder>();integrator::SimulationEngine engine(cfg,{reg},std::make_shared<integrator::RK4Strategy>(),recorder);auto ions=initial();auto result=engine.run(ions);
  REQUIRE(reg->field_model()==&model);double charged=0;for(double dt:recorder->durations){REQUIRE(dt>0);charged+=dt;}
  REQUIRE(std::abs(charged-result.time(0))<1e-16);
  if(contact){REQUIRE_FALSE(result.is_active(0));REQUIRE(result.get_pos(0).z==cfg.domains[0].geometry.length_m);REQUIRE(result.time(0)==result.death_time(0));}
  else {REQUIRE(result.time(0)==cfg.simulation.total_time_s);REQUIRE(engine.steps_completed()<std::ceil(cfg.simulation.total_time_s/cfg.simulation.dt_s)+20);REQUIRE(std::abs(result.get_pos(0).z-(.005-8.75e-6))<1e-14);}
 }
}

TEST_CASE("Engine contacts before on and after a switch keep exact time ownership","[waveform]") {
 for(double offset:{-.5e-9,0.,.5e-9}) {
  TemporaryWaveOutput output;config::FullConfig cfg;cfg.simulation.dt_s=23e-9;cfg.simulation.total_time_s=20e-6;cfg.simulation.enable_openmp=false;cfg.simulation.compute_derived();cfg.physics.enable_space_charge=cfg.physics.enable_reactions=false;cfg.physics.collision_model=config::CollisionModel::NoCollisions;cfg.physics.collision_multi_event_mode=true;cfg.physics.collision_max_events_per_step=4;cfg.output.folder=output.path.string();cfg.output.trajectory_file="contact.h5";
  auto a=uniform();auto wave=term(a,30000,.25);double edge=field_array_square_clock(wave)->next(0)->time_s;
  double ze=.005+.5*12000*edge*edge,ve=12000*edge;
  config::DomainConfig dom;dom.instrument=config::Instrument::TWIMS;dom.geometry.radius_m=1;dom.geometry.length_m=ze+ve*offset+.5*(offset<=0?12000:-8000)*offset*offset;dom.environment.temperature_K=300;dom.environment.pressure_Pa=300;dom.finalize();cfg.domains.push_back(dom);
  auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{wave},&cfg.domains[0]);config::FieldProviderModel model(p);auto reg=std::make_shared<physics::ForceRegistry>(cfg.domains[0]);reg->set_field_model(&model);reg->add_force(std::make_unique<physics::ElectricFieldForce>(p));auto recorder=std::make_shared<IntervalRecorder>();integrator::SimulationEngine engine(cfg,{reg},std::make_shared<integrator::RK4Strategy>(),recorder);auto ions=initial();auto result=engine.run(ions);
  REQUIRE_FALSE(result.is_active(0));REQUIRE(result.get_pos(0).z==dom.geometry.length_m);REQUIRE(reg->field_model()==&model);REQUIRE(result.time(0)==result.death_time(0));
  double charged=0;for(auto h:recorder->durations)charged+=h;
  REQUIRE(std::abs(charged-result.time(0))<1e-16);
  // Existing 1-pm surface criterion plus its 1% curvature guard and roundoff.
  double bound=1.01*integrator::DOMAIN_BOUNDARY_EPSILON+16*std::numeric_limits<double>::epsilon()*dom.geometry.length_m;
  REQUIRE(std::abs(result.time(0)-(edge+offset))*ve<=bound);
 }
}
TEST_CASE("Temporal model ownership and physical state roll back on field failure","[waveform]") {
 TemporaryWaveOutput output;config::FullConfig cfg;cfg.simulation.dt_s=23e-9;cfg.simulation.total_time_s=20e-6;cfg.simulation.enable_openmp=false;cfg.simulation.compute_derived();cfg.physics.enable_space_charge=cfg.physics.enable_reactions=false;cfg.output.folder=output.path.string();cfg.output.trajectory_file="error.h5";
 config::DomainConfig dom;dom.instrument=config::Instrument::TWIMS;dom.geometry.radius_m=1;dom.geometry.length_m=1;dom.environment.temperature_K=300;dom.environment.pressure_Pa=300;dom.finalize();cfg.domains.push_back(dom);
 auto a=uniform();auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{term(a,30000,.25)},&cfg.domains[0]);config::FieldProviderModel model(p);auto reg=std::make_shared<physics::ForceRegistry>(cfg.domains[0]);reg->set_field_model(&model);reg->add_force(std::make_unique<physics::ElectricFieldForce>(p));integrator::SimulationEngine engine(cfg,{reg},std::make_shared<integrator::RK4Strategy>());auto ions=initial();auto pos=ions.get_pos(0),vel=ions.get_vel(0);
 a.valid_mask.assign(8,0);a.Ex.assign(8,NAN);a.Ey.assign(8,NAN);a.Ez.assign(8,NAN);a.phi.assign(8,NAN);
 REQUIRE_THROWS(engine.run(ions));REQUIRE(reg->field_model()==&model);REQUIRE(ions.get_pos(0).z==pos.z);REQUIRE(ions.get_vel(0).z==vel.z);REQUIRE(ions.time(0)==0);REQUIRE(ions.is_active(0));
}
TEST_CASE("Refined final trial retains canonical transition time despite reassociation","[waveform]") {
 auto a=uniform();config::DomainConfig dom;auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{term(a,30000,.25)},&dom);config::FieldProviderModel model(p);
 double begin=1.125/30000.,end=1.25/30000.,elapsed=(end-begin)/100.;double t=begin+elapsed,h=(end-begin)-elapsed;
 REQUIRE(t+h>end);REQUIRE(model.is_discontinuity(end));config::FieldIntervalModel interval(model,begin,end);physics::ForceRegistry reg(dom);reg.set_field_model(&interval);reg.add_force(std::make_unique<physics::ElectricFieldForce>(p));integrator::RK4Strategy rk;auto ions=initial();
 REQUIRE(rk.step_checked(ions,0,t,h,reg,{},{},end));
 REQUIRE(std::abs(ions.get_vel(0).z-12000*h)<1e-14);
 REQUIRE(std::abs(ions.get_pos(0).z-(.005+.5*12000*h*h))<1e-14);
 REQUIRE_THROWS(config::FieldIntervalModel(model,end,end));
 REQUIRE_THROWS(interval.E({0,0,0},NAN));
}
TEST_CASE("Configured eight-phase clocks enumerate the full horizon without side ambiguity","[waveform]") {
 std::vector<FieldArray> arrays;arrays.reserve(8);std::vector<FieldArrayTermRuntime> terms;
 std::map<double,std::vector<std::pair<int,bool>>> events;
 for(int j=0;j<8;++j){arrays.push_back(uniform());arrays.back().Ez.assign(8,1000*(j+1));for(auto& phi:arrays.back().phi)phi*=j+1;terms.push_back(term(arrays.back(),30000,.25,-2*std::acos(-1.)*j/8));long double shift=static_cast<long double>(terms.back().twims_phase_rad)/(2.L*std::acos(-1.L));for(int k=-3;k<153;++k)for(bool falling:{false,true}){double stamp=static_cast<double>((k+(falling?.25L:0.L)-shift)/30000.L);events[stamp].push_back({j,!falling});}}
 config::DomainConfig dom;auto p=std::make_shared<CompositeFieldProvider>(terms,&dom);std::array<bool,8> high{};
 for(auto [stamp,list]:events){if(stamp>0)break;for(auto [j,v]:list)high[j]=v;}
 double t=0;int count=0;
 while(auto next=p->next_discontinuity(t)) {
  if(*next>.005)break;
  REQUIRE(events.count(*next)==1);REQUIRE(p->is_discontinuity(*next));double left=0;for(int j=0;j<8;++j)left+=1000*(j+1)*(high[j]?12:-8);
  REQUIRE(p->get_E_for_trajectory_sided({0,0,0},*next,0,Side::Left).z==Catch::Approx(left).margin(1e-9));
  for(auto [j,v]:events.at(*next))high[j]=v;
  double right=0;for(int j=0;j<8;++j)right+=1000*(j+1)*(high[j]?12:-8);
  REQUIRE(p->get_E_for_trajectory_sided({0,0,0},*next,0,Side::Right).z==Catch::Approx(right).margin(1e-9));
  REQUIRE(*next>t);t=*next;REQUIRE(++count<2500);
 }
 REQUIRE(count>=1200);
}
TEST_CASE("Interval coefficients do not recompute ambiguous phases at rounded interior stages","[waveform]") {
 auto a=uniform();config::DomainConfig dom;int witnessed=0;
 for(int j=0;j<8;++j) {
  auto wave=term(a,30000,.25,-2*std::acos(-1.)*j/8);auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{wave},&dom);config::FieldProviderModel model(p);auto clock=field_array_square_clock(wave);double t=0;
  while(auto e=clock->next(t)) {
   if(e->time_s>.005)break;
   double mid=std::nextafter(e->time_s,-INFINITY),begin=std::nextafter(mid,-INFINITY);double expected=e->edge==Edge::Rising?-8000:12000;
   config::FieldIntervalModel interval(model,begin,e->time_s);
   REQUIRE(interval.E({0,0,0},begin).z==Catch::Approx(expected));
   REQUIRE(interval.E({0,0,0},mid).z==Catch::Approx(expected));
   REQUIRE(interval.E({0,0,0},e->time_s).z==Catch::Approx(expected));
   REQUIRE(model.E({0,0,0},mid).z==Catch::Approx(expected));
   // Retain an independent counterexample to the former direct fmod rule.
   double phase=2*std::acos(-1.)*wave.twims_frequency_Hz*mid+wave.twims_phase_rad;
   double wrapped=std::fmod(std::fmod(phase,2*std::acos(-1.))+2*std::acos(-1.),2*std::acos(-1.));
   double legacy=1000*(wave.twims_offset_V+(wrapped<wave.twims_duty_cycle*2*std::acos(-1.)?wave.twims_amplitude_V:-wave.twims_amplitude_V));
   if(legacy!=expected)++witnessed;
   t=e->time_s;
  }
 }
 REQUIRE(witnessed>0);
}
TEST_CASE("Two-ion contacts across a switch charge each physical interval once","[waveform]") {
 TemporaryWaveOutput output;config::FullConfig cfg;cfg.simulation.dt_s=23e-9;cfg.simulation.total_time_s=20e-6;cfg.simulation.enable_openmp=false;cfg.simulation.compute_derived();cfg.physics.enable_space_charge=cfg.physics.enable_reactions=false;cfg.physics.collision_model=config::CollisionModel::NoCollisions;cfg.physics.collision_multi_event_mode=true;cfg.physics.collision_max_events_per_step=4;cfg.output.folder=output.path.string();cfg.output.trajectory_file="cohort.h5";
 config::DomainConfig dom;dom.instrument=config::Instrument::TWIMS;dom.geometry.radius_m=1;dom.geometry.length_m=.0050001;dom.environment.temperature_K=300;dom.environment.pressure_Pa=300;dom.finalize();cfg.domains.push_back(dom);
 auto a=uniform();auto wave=term(a,30000,.25);double edge=field_array_square_clock(wave)->next(0)->time_s;auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{wave},&cfg.domains[0]);config::FieldProviderModel model(p);auto reg=std::make_shared<physics::ForceRegistry>(cfg.domains[0]);reg->set_field_model(&model);reg->add_force(std::make_unique<physics::ElectricFieldForce>(p));auto recorder=std::make_shared<IntervalRecorder>();integrator::SimulationEngine engine(cfg,{reg},std::make_shared<integrator::RK4Strategy>(),recorder);
 IonState second;second.pos={0,0,.0049996};second.vel={0,0,0};second.mass_kg=second.ion_charge_C=1;second.active=second.born=true;auto pair=core::IonEnsemble::from_legacy({initial().to_legacy()[0],second});auto result=engine.run(pair);
 REQUIRE_FALSE(result.is_active(0));REQUIRE_FALSE(result.is_active(1));REQUIRE(result.death_time(0)<edge);REQUIRE(result.death_time(1)>edge);double charged=0;for(auto dt:recorder->durations)charged+=dt;REQUIRE(std::abs(charged-result.time(0)-result.time(1))<1e-16);REQUIRE(result.time(0)==result.death_time(0));REQUIRE(result.time(1)==result.death_time(1));REQUIRE(reg->field_model()==&model);
}
TEST_CASE("Owned final-stage time is passed exactly to smooth overlays","[waveform]") {
 struct Trace :config::IFieldModel {
  double end;mutable std::vector<double> times;
  explicit Trace(double e):end(e){}
  Vec3 E(const Vec3&,double t)const override{times.push_back(t);return {};}
  bool is_discontinuity(double t)const override{return t==end;}
  std::optional<double> next_discontinuity(double t)const override{return t<end?std::optional<double>{end}:std::optional<double>{};}
 };
 double begin=1.125/30000.,end=1.25/30000.,elapsed=(end-begin)/100.;double t=begin+elapsed,h=(end-begin)-elapsed;REQUIRE(t+h>end);Trace trace(end);config::FieldIntervalModel interval(trace,begin,end);config::DomainConfig dom;physics::ForceRegistry reg(dom);reg.set_field_model(&interval);reg.add_force(std::make_unique<physics::ElectricFieldForce>(dom));integrator::RK4Strategy rk;auto ions=initial();REQUIRE(rk.step_checked(ions,0,t,h,reg,{},{},end));REQUIRE(trace.times.size()==4);REQUIRE(trace.times.back()==end);
}

TEST_CASE("Recognized square waves reject unsupported engine schedules before propagation", "[waveform]") {
 for (int mode=0;mode<6;++mode) {
  TemporaryWaveOutput output; config::FullConfig cfg;
  cfg.simulation.dt_s=23e-9; cfg.simulation.total_time_s=100e-9;
  cfg.simulation.enable_openmp=false; cfg.simulation.compute_derived();
  cfg.physics.enable_space_charge=cfg.physics.enable_reactions=false;
  cfg.output.folder=output.path.string(); cfg.output.trajectory_file="unsupported.h5";
  config::DomainConfig dom; dom.geometry.radius_m=1; dom.geometry.length_m=1;
  dom.environment.temperature_K=300; dom.environment.pressure_Pa=300; dom.finalize();
  cfg.domains.push_back(dom);
  if(mode==0)cfg.simulation.enable_gpu=true;
  if(mode==1)cfg.physics.enable_space_charge=true;
  if(mode==2)cfg.physics.enable_reactions=true;
  if(mode==3)cfg.domains.push_back(dom);
  auto a=uniform();
  auto p=std::make_shared<CompositeFieldProvider>(std::vector<FieldArrayTermRuntime>{term(a,30000,.25)},&dom);
  config::FieldProviderModel model(p);
  std::vector<std::shared_ptr<physics::ForceRegistry>> registries;
  for(const auto& d:cfg.domains) {
   auto reg=std::make_shared<physics::ForceRegistry>(d);reg->set_field_model(&model);
   reg->add_force(std::make_unique<physics::ElectricFieldForce>(p));registries.push_back(reg);
  }
  std::shared_ptr<integrator::IIntegrationStrategy> strategy=std::make_shared<integrator::RK4Strategy>();
  if(mode==4)strategy=std::make_shared<integrator::RK45Strategy>();
  integrator::SimulationEngine engine(cfg,registries,strategy);
  auto ions=initial();if(mode==5)ions.birth_time_data()[0]=1e-9;
  auto pos=ions.get_pos(0),vel=ions.get_vel(0);
  REQUIRE_THROWS_WITH(engine.run(ions),"Discontinuous field waveforms require single-domain fixed CPU RK4, zero birth times, no space charge and no reactions");
  REQUIRE(ions.get_pos(0).z==pos.z);REQUIRE(ions.get_vel(0).z==vel.z);REQUIRE(ions.time(0)==0);
  for(const auto& reg:registries)REQUIRE(reg->field_model()==&model);
 }
}

TEST_CASE("Canonical ordinary square queries preserve plateau values away from switches", "[waveform]") {
 auto a=uniform();config::DomainConfig dom;
 for(double phase:{-.93,0.,.13})for(double duty:{.125,.37,.75}) {
  auto q=term(a,17003.,duty,phase);q.twims_electrode_position_m=.00123;
  for(int i=0;i<1000;++i) {
   double t=(i+.1234567)*.005/1000.;
   double angle=2*std::acos(-1.)*q.twims_frequency_Hz*t-2*std::acos(-1.)*q.twims_electrode_position_m/q.twims_wavelength_m+phase;
   double wrapped=std::fmod(std::fmod(angle,2*std::acos(-1.))+2*std::acos(-1.),2*std::acos(-1.));
   double expected=q.twims_offset_V+(wrapped<duty*2*std::acos(-1.)?q.twims_amplitude_V:-q.twims_amplitude_V);
   REQUIRE(compute_field_array_scale(q,dom,t)==expected);
  }
 }
}
