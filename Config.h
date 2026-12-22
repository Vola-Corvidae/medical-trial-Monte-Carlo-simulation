#pragma once

#include <string>
#include <string_view>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <algorithm>
#include <cctype>

class Config
{
public:
   explicit Config(const std::string& path)
   {
      std::ifstream in(path);
      if (!in.is_open())
         throw std::runtime_error("Cannot open config file: " + path);

      std::string line;
      size_t lineNo = 0;
      while (std::getline(in, line)) {
         ++lineNo;
         // Strip comments
         const auto hash = line.find('#');
         if (hash != std::string::npos) line.erase(hash);

         // Trim whitespace
         auto trim = [](std::string& s) {
            s.erase(s.begin(), std::find_if(s.begin(), s.end(),
               [](unsigned char c) { return !std::isspace(c); }));
            s.erase(std::find_if(s.rbegin(), s.rend(),
               [](unsigned char c) { return !std::isspace(c); }).base(), s.end());
            };
         trim(line);
         if (line.empty()) continue;

         const auto eq = line.find('=');
         if (eq == std::string::npos)
            throw std::runtime_error("Invalid config line " + std::to_string(lineNo)
               + ": '" + line + "'");

         std::string key = line.substr(0, eq);
         std::string val = line.substr(eq + 1);
         trim(key);
         trim(val);

         if (key.empty())
            throw std::runtime_error("Empty key at line " + std::to_string(lineNo));

         if (!data_.emplace(std::move(key), std::move(val)).second)
            throw std::runtime_error("Duplicate key at line " + std::to_string(lineNo));
      }
   }

   const std::string& getString(const std::string& key) const
   {
      auto it = data_.find(key);
      if (it == data_.end())
         throw std::runtime_error("Missing config key: " + key);
      return it->second;
   }

   double getDouble(const std::string& key) const { return parse<double>(key); }
   int    getInt(const std::string& key) const { return parse<int>(key); }
   size_t getSize(const std::string& key) const { return parse<size_t>(key); }
   bool   getBool(const std::string& key) const
   {
      std::string v = getString(key);
      std::transform(v.begin(), v.end(), v.begin(),
         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
      if (v == "true" || v == "1" || v == "yes")  return true;
      if (v == "false" || v == "0" || v == "no") return false;
      throw std::runtime_error("Invalid bool for key '" + key + "': " + getString(key));
   }

private:
   template <typename T>
   T parse(const std::string& key) const
   {
      const std::string& s = getString(key);
      std::istringstream iss(s);
      T value{};
      iss >> value;
      if (iss.fail() || !iss.eof())
         throw std::runtime_error("Cannot parse key '" + key + "' with value '" + s + "'");
      return value;
   }

   std::unordered_map<std::string, std::string> data_;
};