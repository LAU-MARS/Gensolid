// Run with node --test tools/automate/test_draw.mjs
import assert from "node:assert/strict";
import test from "node:test";
import {prepare} from "./web/draw.js";

function normal(scene,corner) {
  const i=3*scene.triangles[corner];
  return Array.from(scene.normals.subarray(i,i+3));
}

function close(actual,expected) {
  // One Float32 rounding step around unity.
  for(let i=0;i<3;i++) assert.ok(Math.abs(actual[i]-expected[i])<=2**-23);
}

function hinge(angle,triangles=[0,1,2, 0,3,1]) {
  return {
    positions:[0,0,0, 1,0,0, 0,1,0, 0,-Math.cos(angle),Math.sin(angle), .5,.5,0],
    triangles,lines:[0,1, 1,2]
  };
}

test("angle weights survive unequal subdivision and triangle reordering",()=>{
  const a=Math.PI/8;
  for(const indices of [[0,1,2, 0,3,1],[0,1,4, 0,4,2, 0,3,1],[0,3,1, 0,4,2, 0,1,4]]){
    const s=prepare(hinge(a,indices));
    close(normal(s,0),[0,Math.sin(a/2),Math.cos(a/2)]);
    for(let i=0;i<indices.length;i++){
      if(indices[i]===0)assert.equal(s.triangles[i],s.triangles[0]);
      assert.ok(Math.abs(Math.hypot(...normal(s,i))-1)<=2**-23);
    }
  }
});

test("creases and folds split lighting only, preserving source and wire coordinates",()=>{
  for(const angle of [Math.PI/4,Math.PI/2,Math.PI]){
    const model=hinge(angle),original=structuredClone(model),s=prepare(model);
    assert.deepEqual(model,original);
    assert.deepEqual([...s.lines],model.lines);
    assert.equal(s.triangles.length,model.triangles.length);
    assert.notEqual(s.triangles[0],s.triangles[3]);
    assert.notEqual(s.triangles[1],s.triangles[5]);
    close(normal(s,0),[0,0,1]);
    close(normal(s,3),[0,Math.sin(angle),Math.cos(angle)]);
    for(let i=0;i<s.triangles.length;i++){
      const a=3*s.triangles[i], b=3*model.triangles[i];
      assert.deepEqual(s.positions.subarray(a,a+3),s.positions.subarray(b,b+3));
    }
  }
});

test("touching only at a vertex or sharing a nonmanifold edge cannot blend sheets",()=>{
  const a=Math.PI/12;
  const contact=prepare(hinge(a,[0,1,2, 0,3,4]));
  assert.notEqual(contact.triangles[0],contact.triangles[3]);
  const junction=prepare(hinge(a,[0,1,2, 0,3,1, 0,1,4]));
  assert.equal(new Set([0,3,6].map(i=>junction.triangles[i])).size,3);
  const inconsistent=prepare(hinge(a,[0,1,2, 0,1,4]));
  assert.notEqual(inconsistent.triangles[0],inconsistent.triangles[3]);
});

test("a crease terminating inside a smooth fan stays split at the tip",()=>{
  const positions=[0,0,0],triangles=[];
  for(let i=0;i<12;i++){
    const a=i*Math.PI/6;
    positions.push(Math.cos(a),Math.sin(a),.8*Math.sin(a/2));
    triangles.push(0,i+1,(i+1)%12+1);
  }
  const s=prepare({positions,triangles,lines:[]});
  assert.notEqual(s.triangles[0],s.triangles.at(-3));
  assert.notEqual(s.triangles[1],s.triangles.at(-1));
});

test("double precision directions survive coincident GPU coordinates",()=>{
  const s=prepare({
    positions:[0,0,0, 1,0,0, 1,Number.EPSILON,0, 0,1,0],
    triangles:[0,1,2],lines:[0,3]
  });
  assert.deepEqual(s.positions.subarray(3,6),s.positions.subarray(6,9));
  for(let i=0;i<3;i++)close(normal(s,i),[0,0,1]);
});

test("wire-only and degenerate inputs keep their original primitives",()=>{
  for(const triangles of [[],[0,0,1]]){
    const s=prepare({positions:[0,0,0, 1,1,1],triangles,lines:[0,1]});
    assert.equal(s.triangles.length,triangles.length);
    assert.deepEqual([...s.lines],[0,1]);
    assert.ok(s.normals.every(v=>v===0));
    assert.ok(s.positions.every(Number.isFinite));
  }
});
