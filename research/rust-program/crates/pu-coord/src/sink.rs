//! Streaming binary result sink and reader.
//!
//! Records are fixed 24-byte little-endian `TheoryResult` values. The writer
//! uses an 8 KiB `BufWriter`; the reader uses an 8 KiB `BufReader` and a
//! 24-byte stack buffer, so reading a multi-gigabyte result file still costs
//! `O(1)` memory.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use pu_core::score::{FNV_OFFSET, RECORD_LEN, TheoryResult, fnv1a};

/// Default I/O buffer for both directions.
pub const SINK_BUFFER: usize = 8 * 1024;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SinkStats {
    pub records: u64,
    pub bytes: u64,
    pub checksum: u64,
}

pub struct BinarySink {
    writer: BufWriter<File>,
    stats: SinkStats,
}

impl BinarySink {
    pub fn create(path: &Path) -> io::Result<Self> {
        let file = File::create(path)?;
        Ok(Self {
            writer: BufWriter::with_capacity(SINK_BUFFER, file),
            stats: SinkStats {
                records: 0,
                bytes: 0,
                checksum: FNV_OFFSET,
            },
        })
    }

    pub fn write(&mut self, result: TheoryResult) -> io::Result<()> {
        let bytes = result.to_bytes();
        self.writer.write_all(&bytes)?;
        self.stats.records += 1;
        self.stats.bytes += RECORD_LEN as u64;
        self.stats.checksum = fnv1a(&bytes, self.stats.checksum);
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<SinkStats> {
        self.writer.flush()?;
        Ok(self.stats)
    }
}

/// Stream every record in `path` through `visit`, returning the same stats
/// the writer would have reported. Rejects a truncated final record.
pub fn read_results<F: FnMut(TheoryResult)>(path: &Path, mut visit: F) -> io::Result<SinkStats> {
    let len = std::fs::metadata(path)?.len();
    if len % RECORD_LEN as u64 != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("result file length {len} is not a multiple of {RECORD_LEN}"),
        ));
    }
    let mut reader = BufReader::with_capacity(SINK_BUFFER, File::open(path)?);
    let mut buf = [0u8; RECORD_LEN];
    let mut stats = SinkStats {
        checksum: FNV_OFFSET,
        ..SinkStats::default()
    };
    loop {
        match reader.read_exact(&mut buf) {
            Ok(()) => {
                stats.records += 1;
                stats.bytes += RECORD_LEN as u64;
                stats.checksum = fnv1a(&buf, stats.checksum);
                visit(TheoryResult::from_bytes(&buf));
            }
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e),
        }
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use pu_core::catalog::all_theories;

    fn temp_path(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("pu-sink-{}-{name}.bin", std::process::id()))
    }

    #[test]
    fn write_then_stream_readback() {
        let path = temp_path("roundtrip");
        let mut sink = BinarySink::create(&path).unwrap();
        let mut written = Vec::new();
        for t in all_theories().take(64) {
            let r = TheoryResult::of(&t);
            sink.write(r).unwrap();
            written.push(r);
        }
        let stats = sink.finish().unwrap();
        assert_eq!(stats.records, 64);
        assert_eq!(stats.bytes, 64 * RECORD_LEN as u64);

        let mut got = Vec::new();
        let read = read_results(&path, |r| got.push(r)).unwrap();
        assert_eq!(read, stats);
        assert_eq!(got, written);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn truncated_file_is_rejected() {
        let path = temp_path("truncated");
        std::fs::write(&path, [0u8; 7]).unwrap();
        let err = read_results(&path, |_| {}).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        std::fs::remove_file(path).unwrap();
    }
}
