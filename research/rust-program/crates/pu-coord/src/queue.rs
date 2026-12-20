//! Fixed-capacity bounded queue with blocking backpressure.
//!
//! Safe Rust: the ring buffer is a pre-filled `Vec<T>` plus head/length
//! indices, guarded by one mutex and two condition variables. Capacity is
//! allocated once and never grows. Both `push` and `pop` block when the queue
//! is full/empty; `close` wakes everyone and turns the queue into a drain.
//!
//! `closed` lives inside the mutex-protected state on purpose: `close` cannot
//! race a waiter that has checked the predicate but not yet parked.

use std::sync::{Condvar, Mutex, MutexGuard};

struct State<T> {
    buf: Vec<T>,
    head: usize,
    len: usize,
    closed: bool,
}

/// A bounded MPMC queue. `T` is a small `Copy` value (a task id or a 24-byte
/// result), so there is no per-message allocation.
pub struct BoundedQueue<T: Copy + Default> {
    state: Mutex<State<T>>,
    not_empty: Condvar,
    not_full: Condvar,
}

impl<T: Copy + Default> BoundedQueue<T> {
    pub fn new(capacity: usize) -> Self {
        assert!(capacity > 0, "queue capacity must be positive");
        Self {
            state: Mutex::new(State {
                buf: vec![T::default(); capacity],
                head: 0,
                len: 0,
                closed: false,
            }),
            not_empty: Condvar::new(),
            not_full: Condvar::new(),
        }
    }

    pub fn capacity(&self) -> usize {
        self.lock().buf.len()
    }

    pub fn len(&self) -> usize {
        self.lock().len
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn is_closed(&self) -> bool {
        self.lock().closed
    }

    fn lock(&self) -> MutexGuard<'_, State<T>> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Enqueue, blocking while the queue is full. Returns `false` if the
    /// queue was closed before the value could be enqueued.
    pub fn push(&self, value: T) -> bool {
        let mut state = self.lock();
        while state.len == state.buf.len() && !state.closed {
            state = self.not_full.wait(state).unwrap_or_else(|e| e.into_inner());
        }
        if state.closed {
            return false;
        }
        let tail = (state.head + state.len) % state.buf.len();
        state.buf[tail] = value;
        state.len += 1;
        drop(state);
        self.not_empty.notify_one();
        true
    }

    /// Dequeue, blocking while empty and open. After `close`, drains what is
    /// left and then returns `None`.
    pub fn pop(&self) -> Option<T> {
        let mut state = self.lock();
        while state.len == 0 && !state.closed {
            state = self
                .not_empty
                .wait(state)
                .unwrap_or_else(|e| e.into_inner());
        }
        if state.len == 0 {
            return None;
        }
        let value = state.buf[state.head];
        state.head = (state.head + 1) % state.buf.len();
        state.len -= 1;
        drop(state);
        self.not_full.notify_one();
        Some(value)
    }

    /// No further pushes are accepted; blocked consumers wake and drain.
    pub fn close(&self) {
        let mut state = self.lock();
        state.closed = true;
        drop(state);
        self.not_empty.notify_all();
        self.not_full.notify_all();
    }
}

impl<T: Copy + Default> Drop for BoundedQueue<T> {
    fn drop(&mut self) {
        self.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::sync::mpsc;
    use std::thread;
    use std::time::Duration;

    #[test]
    fn fifo_roundtrip() {
        let q = BoundedQueue::<u16>::new(4);
        for i in 0..4 {
            assert!(q.push(i));
        }
        for i in 0..4 {
            assert_eq!(q.pop(), Some(i));
        }
        q.close();
        assert_eq!(q.pop(), None);
    }

    #[test]
    fn close_drains_then_ends() {
        let q = BoundedQueue::<u16>::new(4);
        q.push(7);
        q.push(9);
        q.close();
        assert_eq!(q.pop(), Some(7));
        assert_eq!(q.pop(), Some(9));
        assert_eq!(q.pop(), None);
        assert!(!q.push(11));
    }

    #[test]
    fn push_blocks_until_space() {
        let q = Arc::new(BoundedQueue::<u16>::new(2));
        assert!(q.push(0));
        assert!(q.push(1));
        let (tx, rx) = mpsc::channel();
        let q2 = Arc::clone(&q);
        let producer = thread::spawn(move || {
            let ok = q2.push(2);
            tx.send(ok).unwrap();
        });
        // The producer must be blocked while the queue is full.
        assert!(matches!(
            rx.recv_timeout(Duration::from_millis(50)),
            Err(mpsc::RecvTimeoutError::Timeout)
        ));
        assert_eq!(q.pop(), Some(0));
        assert!(rx.recv_timeout(Duration::from_secs(2)).unwrap());
        assert_eq!(q.pop(), Some(1));
        assert_eq!(q.pop(), Some(2));
        producer.join().unwrap();
        q.close();
    }

    #[test]
    fn many_producers_lose_nothing() {
        const THREADS: u32 = 4;
        const PER: u32 = 250;
        let q = Arc::new(BoundedQueue::<u32>::new(16));
        let mut producers = Vec::new();
        for t in 0..THREADS {
            let q = Arc::clone(&q);
            producers.push(thread::spawn(move || {
                for i in 0..PER {
                    assert!(q.push(t * PER + i));
                }
            }));
        }
        let consumer = thread::spawn({
            let q = Arc::clone(&q);
            move || {
                let mut seen = 0u32;
                let mut sum = 0u64;
                while let Some(v) = q.pop() {
                    seen += 1;
                    sum += v as u64;
                }
                (seen, sum)
            }
        });
        for p in producers {
            p.join().unwrap();
        }
        q.close();
        let (seen, sum) = consumer.join().unwrap();
        assert_eq!(seen, THREADS * PER);
        assert_eq!(sum, (0..THREADS * PER).map(u64::from).sum::<u64>());
    }
}
