#pragma once

#include <memory>
#include <deque>
#include <mutex>
#include <condition_variable>

template<class MsgType>
class MsgQueue
{
public:
   MsgQueue()
   {
   }

   void postMsg(std::shared_ptr<MsgType> msg)
   {
      std::unique_lock lg(queueMtx);
      queue_.push_back(msg);
      cv_.notify_one();
   }

   void postMsgOnce(std::shared_ptr<MsgType> msg)
   {
      std::unique_lock lg(queueMtx);
      for (auto item : queue_)
         if (item->id == msg->id)
            return;
      queue_.push_back(msg);
      cv_.notify_one();
   }

   std::shared_ptr<MsgType> getMsg()
   {
      std::unique_lock lg(queueMtx);
      while (queue_.empty())
         cv_.wait(lg);
      auto msg = queue_.front();
      queue_.pop_front();
      return msg;
   }

private:
   std::deque<std::shared_ptr<MsgType>> queue_;
   std::mutex queueMtx;
   std::condition_variable cv_;
};