//! Explicit GPU test. The default test suite does not require a graphics adapter.
#![cfg(feature = "native")]

use std::{collections::HashSet, sync::mpsc};

use gensolid_core::{Error, Precision, Result};
use gensolid_math::{Frame, Point3, Vec3};
use gensolid_viewer::{
    import::step,
    render::{DEPTH_FORMAT, Renderer},
    scene::{
        Occurrence, Scene,
        camera::{Camera, View},
    },
};

const SIDE: u32 = 512;
const FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
const SIZE: wgpu::Extent3d = wgpu::Extent3d {
    width: SIDE,
    height: SIDE,
    depth_or_array_layers: 1,
};

type Capture<'a> =
    Box<dyn FnMut(Option<usize>, &HashSet<usize>, bool, bool) -> Result<Vec<u8>> + 'a>;

fn setup(scene: &Scene, clip: [[f32; 4]; 4]) -> Result<Capture<'_>> {
    let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor::from_env_or_default());
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        ..Default::default()
    }))
    .map_err(|e| Error::unsupported(e.to_string()))?;
    let info = adapter.get_info();
    eprintln!(
        "Offscreen: {} ({:?}, {:?})",
        info.name, info.backend, info.device_type
    );
    let (device, queue) =
        pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default()))
            .map_err(|e| Error::unsupported(e.to_string()))?;
    let texture = |format, usage| {
        device.create_texture(&wgpu::TextureDescriptor {
            label: Some("Viewer test"),
            size: SIZE,
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | usage,
            view_formats: &[],
        })
    };
    let image = texture(FORMAT, wgpu::TextureUsages::COPY_SRC);
    let color = image.create_view(&Default::default());
    let depth =
        texture(DEPTH_FORMAT, wgpu::TextureUsages::empty()).create_view(&Default::default());
    let readback = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("Viewer readback"),
        size: u64::from(SIDE * SIDE * 4),
        usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
        mapped_at_creation: false,
    });
    let mut renderer = Renderer::new(&device, FORMAT, 1);
    renderer.set_scene(&device, scene)?;
    Ok(Box::new(move |selected, hidden, solid, edges| {
        renderer.update_instances(&queue, scene, selected, hidden);
        let mut encoder = device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &color,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &depth,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(1.0),
                        store: wgpu::StoreOp::Discard,
                    }),
                    stencil_ops: None,
                }),
                ..Default::default()
            });
            renderer.draw(&queue, &mut pass, clip, solid, edges);
        }
        encoder.copy_texture_to_buffer(
            image.as_image_copy(),
            wgpu::TexelCopyBufferInfo {
                buffer: &readback,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(SIDE * 4),
                    rows_per_image: None,
                },
            },
            SIZE,
        );
        queue.submit([encoder.finish()]);
        let slice = readback.slice(..);
        let (tx, rx) = mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |result| {
            let _ = tx.send(result);
        });
        device
            .poll(wgpu::PollType::Wait)
            .map_err(|e| Error::internal(e.to_string()))?;
        rx.try_recv()
            .map_err(|e| Error::internal(e.to_string()))?
            .map_err(|e| Error::internal(e.to_string()))?;
        let pixels = slice.get_mapped_range().to_vec();
        readback.unmap();
        Ok(pixels)
    }))
}

fn coverage(pixels: &[u8]) -> usize {
    pixels
        .as_chunks::<4>()
        .0
        .iter()
        .filter(|p| p[3] != 0)
        .count()
}

#[test]
#[ignore = "requires a working wgpu adapter and readback support"]
fn assembly_selection_and_visibility_reach_the_framebuffer() -> Result<()> {
    let scene = step::read(include_str!("../examples/assembly.step"))?.scene;
    let mut camera = Camera::new(scene.bounds);
    camera.preset(View::Top);
    let mut capture = setup(
        &scene,
        camera.clip_from_scene(f64::from(SIDE), f64::from(SIDE)),
    )?;
    let full = capture(None, &HashSet::new(), true, true)?;
    assert!(coverage(&full) > 0 && coverage(&full) < (SIDE * SIDE) as usize);
    assert!(
        full.as_chunks::<4>()
            .0
            .iter()
            .any(|p| p[2] > p[0] && p[3] == 255)
    );
    // Isolate the repeated washers. Their placements do not overlap in this view.
    let mut hidden: HashSet<_> = (0..scene.occurrences.len()).collect();
    assert_eq!(coverage(&capture(None, &hidden, true, true)?), 0);
    let washers: Vec<_> = scene
        .occurrences
        .iter()
        .enumerate()
        .filter_map(|(i, o)| (o.path.last() == Some(&749)).then_some(i))
        .collect();
    assert_eq!(washers.len(), 8);
    for id in &washers {
        hidden.remove(id);
    }
    let plain = capture(None, &hidden, true, false)?;
    let highlighted = capture(Some(washers[0]), &hidden, true, false)?;
    assert_eq!(coverage(&highlighted), coverage(&plain));
    let changed = plain
        .as_chunks::<4>()
        .0
        .iter()
        .zip(highlighted.as_chunks::<4>().0.iter())
        .filter(|(a, b)| a != b)
        .count();
    assert!(changed > 0 && changed < coverage(&plain));
    hidden.insert(washers[0]);
    let seven = capture(None, &hidden, true, false)?;
    assert!(coverage(&seven) > 0 && coverage(&seven) < coverage(&plain));
    // Hiding one placement must leave the other seven at their old locations.
    for (old, new) in plain
        .as_chunks::<4>()
        .0
        .iter()
        .zip(seven.as_chunks::<4>().0.iter())
    {
        if new[3] != 0 {
            assert_eq!(old, new);
        }
    }
    let wires = capture(None, &hidden, false, true)?;
    assert!(coverage(&wires) > 0 && coverage(&wires) < coverage(&seven));
    Ok(())
}

// This synthetic grid exercises full instance ranges and visibility compaction.
// It is deliberately a single prototype and makes no performance assertions.
#[test]
#[ignore = "requires a working wgpu adapter and readback support"]
fn hundred_thousand_placements_of_one_step_block() -> Result<()> {
    let block = step::read(include_str!(
        "../../gensolid-step/tests/fixtures/block.step"
    ))?
    .scene;
    assert_eq!(block.prototypes.len(), 1);
    let mut occurrences = Vec::with_capacity(100_000);
    for row in 0..250 {
        for column in 0..400 {
            let at = Point3::new(f64::from(column * 3), f64::from(row * 4), 0.0);
            occurrences.push(Occurrence {
                prototype: 0,
                transform: Frame::new(at, Vec3::Z, Vec3::X, &Precision::DEFAULT)?,
                name: String::new(),
                root: block.prototypes[0].item,
                path: Vec::new(),
            });
        }
    }
    let scene = Scene::new(block.prototypes, occurrences)?;
    // A 2 x 3 x 4 mm block sits in a 3 x 4 mm cell. Place each cell's centre
    // at a distinct sample, leaving the remaining target transparent.
    let pixel = 2.0 / SIDE as f32;
    let clip = [
        [pixel / 3.0, 0.0, 0.0, 0.0],
        [0.0, pixel / 4.0, 0.0, 0.0],
        [0.0, 0.0, -0.2, 0.0],
        [0.0, 0.0, 0.5, 1.0],
    ];
    let mut capture = setup(&scene, clip)?;
    let all = capture(None, &HashSet::new(), true, false)?;
    assert_eq!(coverage(&all), 100_000);
    let hidden = (0..100_000).step_by(2).collect();
    let odd = capture(None, &hidden, true, false)?;
    assert_eq!(coverage(&odd), 50_000);
    for (i, rgba) in odd.as_chunks::<4>().0.iter().enumerate() {
        let (x, y) = (i % SIDE as usize, i / SIDE as usize);
        let active = (56..456).contains(&x) && (131..381).contains(&y) && x % 2 == 1;
        assert_eq!(
            rgba[3] != 0,
            active,
            "unexpected coverage at pixel ({x}, {y})"
        );
    }
    Ok(())
}
