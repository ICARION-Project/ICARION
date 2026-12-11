// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include "IFieldModel.h"
namespace ICARION::config {
// Immutable interval context; no shared mutable waveform state or shifted times.
class FieldIntervalModel final : public IFieldModel {
    const IFieldModel& source_; double begin_,end_; bool begin_event_,end_event_;
    std::unique_ptr<IFieldModel> prepared_;
public:
    FieldIntervalModel(const IFieldModel& source,double begin,double end)
        :source_(source),begin_(begin),end_(end),
         begin_event_(source.is_discontinuity(begin)),end_event_(source.is_discontinuity(end)){
        if(!std::isfinite(begin) || !std::isfinite(end) || !(end>begin))
            throw std::invalid_argument("Nonadvancing field interval");
        if(auto next=source.next_discontinuity(begin);next && end>*next)
            throw std::invalid_argument("Field interval crosses a discontinuity");
        prepared_=source.prepare_interval(begin,end);
    }
    std::optional<double> integration_interval_end() const override {
        return end_;
    }
    Vec3 E(const Vec3& p,double t) const override {return E_for_trajectory(p,t,0);}
    Vec3 E_for_trajectory(const Vec3& p,double t,std::size_t id) const override {
        if(!std::isfinite(t) || t<begin_ || t>end_)
            throw std::runtime_error("Field stage outside its owned time interval");
        if(prepared_)return prepared_->E_for_trajectory(p,t,id);
        if(begin_event_ && t==begin_)return source_.E_for_trajectory_sided(p,t,id,timefield::Side::Right);
        if(end_event_ && t==end_)return source_.E_for_trajectory_sided(p,t,id,timefield::Side::Left);
        return source_.E_for_trajectory(p,t,id);
    }
    std::shared_ptr<const geometry::IConductorGeometry> conductor_geometry() const override {
        return source_.conductor_geometry();
    }
    void validate_contact_approach(const Vec3& a,const Vec3& b) const override {source_.validate_contact_approach(a,b);}
    Vec3 B(const Vec3& p,double t) const override{return source_.B(p,t);}
    bool has_B() const override{return source_.has_B();}
};
}
