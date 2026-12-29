//! Viewport telemetry. Keep driver calls off the render thread.
use std::time::{Duration, Instant};

#[derive(Default)]
pub struct FrameRate {
    start: Option<Instant>,
    intervals: u32,
    pub fps: Option<f64>,
}

impl FrameRate {
    // The first present establishes the baseline, not a completed interval.
    pub fn presented(&mut self, now: Instant) {
        let Some(start) = self.start else {
            self.start = Some(now);
            return;
        };
        self.intervals += 1;
        let elapsed = now.duration_since(start);
        if elapsed >= Duration::from_millis(500) {
            self.fps = Some(f64::from(self.intervals) / elapsed.as_secs_f64());
            self.intervals = 0;
            self.start = Some(now);
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Memory {
    pub used: u64,
    pub total: u64,
}

#[derive(Clone, Copy)]
pub struct Metrics {
    pub memory: Option<Memory>,
    pub fps: Option<f64>,
    pub paused: bool,
}

#[cfg(any(target_os = "windows", target_os = "linux"))]
mod nvidia {
    use super::{Duration, Instant, Memory};
    use nvml_wrapper::Nvml;
    use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

    fn driver() -> Option<Nvml> {
        #[cfg(target_os = "windows")]
        {
            let system = std::path::PathBuf::from(std::env::var_os("SystemRoot")?);
            let path = system.join("System32").join("nvml.dll");
            Nvml::builder().lib_path(path.as_os_str()).init().ok()
        }
        #[cfg(target_os = "linux")]
        Nvml::init().ok()
    }

    // wgpu reports the PCI model, but not the bus address. Never guess which
    // physical GPU is presenting when the same model is installed twice.
    fn unique_index(ids: impl Iterator<Item = u32>, target: u32) -> Option<u32> {
        let mut matches = ids.enumerate().filter(|(_, id)| *id == target);
        let (index, _) = matches.next()?;
        matches.next().is_none().then_some(index as u32)
    }

    pub struct Monitor {
        request: SyncSender<()>,
        response: Receiver<Option<Memory>>,
        last_poll: Option<Instant>,
        latest: Option<Memory>,
    }

    impl Monitor {
        pub fn new(info: &wgpu::AdapterInfo) -> Option<Self> {
            if info.vendor != 0x10de {
                return None;
            }
            let target = (info.device << 16) | info.vendor;
            let (request, ticks) = sync_channel(1);
            let (updates, response) = sync_channel(1);
            std::thread::Builder::new()
                .name("gpu-memory".into())
                .spawn(move || -> Option<()> {
                    let nvml = driver()?;
                    let ids = (0..nvml.device_count().ok()?)
                        .map(|i| Some(nvml.device_by_index(i).ok()?.pci_info().ok()?.pci_device_id))
                        .collect::<Option<Vec<_>>>()?;
                    let index = unique_index(ids.into_iter(), target)?;
                    let device = nvml.device_by_index(index).ok()?;
                    while ticks.recv().is_ok() {
                        let memory = device
                            .memory_info()
                            .ok()
                            .filter(|m| m.total > 0 && m.used <= m.total)
                            .map(|m| Memory {
                                used: m.used,
                                total: m.total,
                            });
                        updates.send(memory).ok()?;
                    }
                    Some(())
                })
                .ok()?;
            Some(Self {
                request,
                response,
                last_poll: None,
                latest: None,
            })
        }

        pub fn sample(&mut self) -> Option<Memory> {
            let now = Instant::now();
            if self
                .last_poll
                .is_none_or(|t| now.duration_since(t) >= Duration::from_secs(1))
            {
                let _ = self.request.try_send(());
                self.last_poll = Some(now);
            }
            match self.response.try_recv() {
                Ok(value) => self.latest = value,
                Err(std::sync::mpsc::TryRecvError::Disconnected) => self.latest = None,
                Err(std::sync::mpsc::TryRecvError::Empty) => {}
            }
            self.latest
        }
    }

    #[test]
    fn matches_only_the_selected_adapter() {
        let target = 0x28ba_10de;
        let other = 0x2704_10de;
        assert_eq!(unique_index([other, target].into_iter(), target), Some(1));
        assert_eq!(unique_index([other].into_iter(), target), None);
        assert_eq!(unique_index([target, target].into_iter(), target), None);
    }
}

#[cfg(any(target_os = "windows", target_os = "linux"))]
pub use nvidia::Monitor;

#[cfg(not(any(target_os = "windows", target_os = "linux")))]
pub struct Monitor;

#[cfg(not(any(target_os = "windows", target_os = "linux")))]
impl Monitor {
    pub fn new(_: &wgpu::AdapterInfo) -> Option<Self> {
        None
    }

    pub fn sample(&mut self) -> Option<Memory> {
        None
    }
}

#[test]
fn counts_present_intervals_and_accounts_for_slow_frames() {
    let mut rate = FrameRate::default();
    let start = Instant::now();
    for i in 0..30 {
        rate.presented(start + Duration::from_millis(16 * i));
    }
    assert!(rate.fps.is_none());
    rate.presented(start + Duration::from_millis(500));
    assert_eq!(rate.fps, Some(60.0));
    rate.presented(start + Duration::from_millis(750));
    rate.presented(start + Duration::from_millis(1500));
    assert_eq!(rate.fps, Some(2.0));
}
