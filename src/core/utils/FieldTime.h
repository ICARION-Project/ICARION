// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>
namespace ICARION::timefield {
enum class Side { Point, Left, Right };
enum class Edge { Rising, Falling };
struct Transition { double time_s; std::int64_t cycle; Edge edge; };
// Periodic square wave in turns: f*t + phase_turns. Events own their rounded
// double timestamps. Equality, not a tolerance band, defines an event group.
class SquareClock {
    long double f_, phase_, duty_;
public:
    SquareClock(double frequency, long double phase_turns, double duty)
        : f_(frequency), phase_(phase_turns), duty_(duty) {
        if (!(frequency>0) || !std::isfinite(frequency) || !std::isfinite(phase_) ||
            !(duty>=0 && duty<=1)) throw std::invalid_argument("Invalid square-wave clock");
    }
    std::vector<Transition> neighbors(double t) const {
        if (!std::isfinite(t)) throw std::invalid_argument("Nonfinite field time");
        if(duty_==0 || duty_==1)return {};
        const long double k=std::floor(static_cast<long double>(t)*f_+phase_);
        if(k<=static_cast<long double>(std::numeric_limits<std::int64_t>::min()) ||
           k>=static_cast<long double>(std::numeric_limits<std::int64_t>::max()))
            throw std::runtime_error("Square-wave cycle identity overflow");
        const auto base=static_cast<std::int64_t>(k);
        if(base<std::numeric_limits<std::int64_t>::min()+4 ||
           base>std::numeric_limits<std::int64_t>::max()-4)
            throw std::runtime_error("Square-wave cycle identity overflow");
        std::vector<Transition> events;
        for(int j=-2;j<=2;++j){auto cycle=base+j;
            for(auto edge:{Edge::Rising,Edge::Falling}){
                auto q=(static_cast<long double>(cycle)+(edge==Edge::Falling?duty_:0.L)-phase_)/f_;
                double stamp=static_cast<double>(q);
                if(!std::isfinite(stamp))throw std::runtime_error("Nonfinite square-wave transition");
                events.push_back({stamp,cycle,edge});
            }
        }
        std::sort(events.begin(),events.end(),[](auto a,auto b){return a.time_s<b.time_s;});
        for(std::size_t i=1;i<events.size();++i)
            if(!(events[i-1].time_s<events[i].time_s))
                throw std::runtime_error("Distinct square-wave transitions cannot be resolved in double time");
        return events;
    }
    std::optional<Transition> next(double t) const {
        for(auto e:neighbors(t))if(e.time_s>t)return e;
        if(duty_==0 || duty_==1)return {};
        throw std::runtime_error("Cannot prove next square-wave transition");
    }
    bool high(double t,Side side) const {
        if(duty_==0)return false;
        if(duty_==1)return true;
        std::optional<Transition> previous;
        for(auto e:neighbors(t))if(e.time_s<t || (side!=Side::Left && e.time_s==t))previous=e;
        if(!previous)throw std::runtime_error("Cannot prove square-wave interval identity");
        return previous->edge==Edge::Rising;
    }
};
}
