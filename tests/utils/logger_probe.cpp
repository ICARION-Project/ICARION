// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
#include "core/log/Logger.h"
#include <json/json.h>
#include <fstream>
#include <stdexcept>
#include <thread>

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    Json::Value input;
    std::ifstream file(argv[3]);
    Json::CharReaderBuilder reader;
    std::string errors;
    if (!Json::parseFromStream(reader, file, &input, &errors)) return 2;
    ICARION::log::Logger::init(input.get("level", "DEBUG").asString(), argv[2], argv[1],
                              input.get("rotation_mb", 50).asUInt());
    std::vector<std::shared_ptr<spdlog::logger>> loggers;
    for (const auto& event : input["events"])
        loggers.push_back(ICARION::log::Logger::get(event["cat"].asString()));
    auto emit = [&](Json::ArrayIndex index) {
        const auto& event = input["events"][index];
        loggers[index]->log(static_cast<spdlog::level::level_enum>(event.get("severity", 2).asInt()),
                            "{}", event["msg"].asString());
    };
    if (input.get("concurrent", false).asBool()) {
        std::vector<std::thread> workers;
        for (Json::ArrayIndex worker = 0; worker < 8; ++worker)
            workers.emplace_back([&, worker] {
                for (Json::ArrayIndex i = worker; i < input["events"].size(); i += 8) emit(i);
            });
        for (auto& worker : workers) worker.join();
    } else {
        for (Json::ArrayIndex i = 0; i < input["events"].size(); ++i) emit(i);
    }
    for (const auto& logger : loggers) logger->flush();
    ICARION::log::Logger::shutdown();
}
