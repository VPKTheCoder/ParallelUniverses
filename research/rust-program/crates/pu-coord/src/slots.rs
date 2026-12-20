//! Admission control: at most `cap` tasks in flight, tracked with one
//! mutex and one condition variable. The peak is recorded for the run
//! report. Slots can be closed on a failure path, which makes blocked
//! acquirers return instead of hanging.

use std::sync::{Condvar, Mutex};

#[derive(Debug, Default)]
struct State {
    active: usize,
    peak: usize,
    closed: bool,
}

#[derive(Debug, Default)]
pub struct Slots {
    state: Mutex<State>,
    released: Condvar,
}

impl Slots {
    pub fn new() -> Self {
        Self::default()
    }

    /// Block until fewer than `cap` tasks are active and take a slot.
    /// Returns `false` if the slots were closed first.
    pub fn acquire(&self, cap: usize) -> bool {
        assert!(cap > 0, "slot capacity must be positive");
        let mut state = self.lock();
        while state.active >= cap && !state.closed {
            state = self.released.wait(state).unwrap_or_else(|e| e.into_inner());
        }
        if state.closed {
            return false;
        }
        state.active += 1;
        state.peak = state.peak.max(state.active);
        true
    }

    pub fn release(&self) {
        let mut state = self.lock();
        // Balanced in correct use; saturate rather than wrap on a bug.
        state.active = state.active.saturating_sub(1);
        drop(state);
        self.released.notify_one();
    }

    /// Wake every blocked acquirer; they return `false`.
    pub fn close(&self) {
        let mut state = self.lock();
        state.closed = true;
        drop(state);
        self.released.notify_all();
    }

    pub fn active(&self) -> usize {
        self.lock().active
    }

    pub fn peak(&self) -> usize {
        self.lock().peak
    }

    pub fn is_closed(&self) -> bool {
        self.lock().closed
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::thread;

    #[test]
    fn never_exceeds_capacity() {
        let slots = Arc::new(Slots::new());
        let mut handles = Vec::new();
        for _ in 0..8 {
            let slots = Arc::clone(&slots);
            handles.push(thread::spawn(move || {
                assert!(slots.acquire(2));
                thread::yield_now();
                slots.release();
            }));
        }
        for h in handles {
            h.join().unwrap();
        }
        assert!(slots.peak() <= 2, "peak={}", slots.peak());
        assert_eq!(slots.active(), 0);
    }

    #[test]
    fn close_wakes_blocked_acquirers() {
        let slots = Arc::new(Slots::new());
        assert!(slots.acquire(1));
        let waiter = {
            let slots = Arc::clone(&slots);
            thread::spawn(move || slots.acquire(1))
        };
        slots.close();
        assert!(!waiter.join().unwrap());
        slots.release();
    }
}
