// Streaming access to large inputs without loading them whole.
//
//   HxlgReader     — reads a .hxlg (hex-ca-lineage-genomes-v1) header, then any range of any
//                    section with positional reads. chunks() walks organisms in id order with
//                    reusable buffers, so memory is O(chunk), not O(file).
//   readJsonlStream — async iterator over JSON Lines, plain or gzip (including the
//                    one-gzip-member-per-line files run.js writes), one line at a time.
//   RecordStore    — fixed-width binary records on disk: append in order, random reads through
//                    a bounded LRU block cache. Used for prepared per-organism data.

const fs = require('fs');
const zlib = require('zlib');
const readline = require('readline');

const TYPES = {Int8Array, Uint8Array, Int16Array, Uint16Array, Int32Array, Uint32Array, Float32Array, Float64Array};

class HxlgReader {
    constructor(file) {
        this.file = file;
        this.fd = fs.openSync(file, 'r');
        this.size = fs.fstatSync(this.fd).size;
        const pre = Buffer.alloc(12);
        fs.readSync(this.fd, pre, 0, 12, 0);
        if (pre.toString('latin1', 0, 4) !== 'HXLG') throw new Error(file + ' is not a lineage + genomes file (missing HXLG marker)');
        const headerLen = pre.readUInt32LE(8);
        const hb = Buffer.alloc(headerLen);
        fs.readSync(this.fd, hb, 0, headerLen, 12);
        this.header = JSON.parse(hb.toString('utf8'));
        this.dataStart = (12 + headerLen + 3) & ~3;
        this.sections = Object.fromEntries(this.header.sections.map(s => [s.name, s]));
        this.organisms = this.header.organisms;
        this.ncond = this.header.ncond;
        this._bufs = {};
    }
    // Reads `count` elements of a section starting at element `start` into `into` (a typed array
    // of the section's type, length ≥ count) or a new array. Returns a view of length count.
    read(name, start, count, into) {
        const s = this.sections[name], T = TYPES[s.type];
        if (start < 0 || start + count > s.length) throw new Error(`read ${name}[${start}..${start + count}) outside 0..${s.length}`);
        const out = into && into.length >= count ? into.subarray(0, count) : new T(count);
        const bytes = count * T.BYTES_PER_ELEMENT;
        let off = 0;
        const target = Buffer.from(out.buffer, out.byteOffset, bytes);
        while (off < bytes) {
            const k = fs.readSync(this.fd, target, off, bytes - off, this.dataStart + s.offset + start * T.BYTES_PER_ELEMENT + off);
            if (k <= 0) throw new Error('unexpected end of ' + this.file);
            off += k;
        }
        return out;
    }
    _buf(name, count) {
        const T = TYPES[this.sections[name].type];
        if (!this._bufs[name] || this._bufs[name].length < count) this._bufs[name] = new T(Math.max(count, 1));
        return this._bufs[name];
    }
    // One chunk of organisms [start, start+count): parent, founder, birth, death, deltaStart
    // (count+1 entries, absolute indices) and the chunk's deltas (deltaCond/deltaVal, starting at
    // deltaStart[0]). Arrays are views into buffers reused by the next call.
    chunk(start, count) {
        const c = {start, count};
        for (const k of ['parent', 'founder', 'birth', 'death']) c[k] = this.read(k, start, count, this._buf(k, count));
        c.deltaStart = this.read('deltaStart', start, count + 1, this._buf('deltaStart', count + 1));
        const d0 = c.deltaStart[0], nd = c.deltaStart[count] - d0;
        c.deltaBase = d0;
        c.deltaCond = this.read('deltaCond', d0, nd, this._buf('deltaCond', nd));
        c.deltaVal = this.read('deltaVal', d0, nd, this._buf('deltaVal', nd));
        return c;
    }
    *chunks(chunkSize, from = 0) {
        for (let s = from; s < this.organisms; s += chunkSize) yield this.chunk(s, Math.min(chunkSize, this.organisms - s));
    }
    close() { if (this.fd !== null) { fs.closeSync(this.fd); this.fd = null; } }
}

// Async iterator of parsed JSON lines. Gzip is detected from the magic bytes; Node's gunzip
// stream reads concatenated members, so append-only files from run.js work.
async function* readJsonlStream(file) {
    const fd = fs.openSync(file, 'r'), magic = Buffer.alloc(2);
    fs.readSync(fd, magic, 0, 2, 0); fs.closeSync(fd);
    let input = fs.createReadStream(file, {highWaterMark: 1 << 20});
    if (magic[0] === 0x1f && magic[1] === 0x8b) input = input.pipe(zlib.createGunzip());
    const rl = readline.createInterface({input, crlfDelay: Infinity});
    for await (const line of rl) if (line.trim()) yield JSON.parse(line);
}

// Fixed-width records. Writes go through append() strictly in record order (so a resumed job
// truncates to the last completed chunk first); reads go through a bounded LRU of blocks.
class RecordStore {
    constructor(file, recordBytes, {cacheBytes = 32 << 20, blockRecords = 4096, create = false} = {}) {
        this.file = file; this.rb = recordBytes;
        if (create || !fs.existsSync(file)) fs.writeFileSync(file, Buffer.alloc(0));
        this.fd = fs.openSync(file, 'r+');
        this.records = Math.floor(fs.fstatSync(this.fd).size / recordBytes);
        this.blockRecords = blockRecords;
        this.maxBlocks = Math.max(2, Math.floor(cacheBytes / (blockRecords * recordBytes)));
        this.cache = new Map();   // block index → Buffer (Map keeps insertion order: LRU by re-insert)
        this.hits = 0; this.misses = 0;
    }
    truncate(records) {
        fs.ftruncateSync(this.fd, records * this.rb); this.records = records; this.cache.clear();
    }
    append(buf) {   // buf: Buffer/Uint8Array holding whole records
        if (buf.length % this.rb) throw new Error('append of a partial record');
        fs.writeSync(this.fd, buf, 0, buf.length, this.records * this.rb);
        // Blocks overlapping the appended range may be cached as partial: drop them.
        const first = Math.floor(this.records / this.blockRecords);
        this.records += buf.length / this.rb;
        for (const k of [...this.cache.keys()]) if (k >= first) this.cache.delete(k);
    }
    _block(b) {
        let blk = this.cache.get(b);
        if (blk) { this.hits++; this.cache.delete(b); this.cache.set(b, blk); return blk; }
        this.misses++;
        const n = Math.min(this.blockRecords, this.records - b * this.blockRecords);
        blk = Buffer.alloc(n * this.rb);
        fs.readSync(this.fd, blk, 0, blk.length, b * this.blockRecords * this.rb);
        this.cache.set(b, blk);
        if (this.cache.size > this.maxBlocks) this.cache.delete(this.cache.keys().next().value);
        return blk;
    }
    // Returns a Buffer view of record i (valid until the cache evicts it: copy if kept).
    get(i) {
        if (i < 0 || i >= this.records) throw new Error(`record ${i} outside 0..${this.records - 1} in ${this.file}`);
        const b = Math.floor(i / this.blockRecords), blk = this._block(b), o = (i - b * this.blockRecords) * this.rb;
        return blk.subarray(o, o + this.rb);
    }
    // Sequential range read into a caller buffer (bypasses the cache).
    readRange(start, count, into) {
        const bytes = count * this.rb, out = into && into.length >= bytes ? into.subarray(0, bytes) : Buffer.alloc(bytes);
        let off = 0;
        while (off < bytes) { const k = fs.readSync(this.fd, out, off, bytes - off, start * this.rb + off); if (k <= 0) throw new Error('unexpected end of ' + this.file); off += k; }
        return out;
    }
    close() { if (this.fd !== null) { fs.closeSync(this.fd); this.fd = null; } this.cache.clear(); }
}

module.exports = {HxlgReader, readJsonlStream, RecordStore, TYPES};
