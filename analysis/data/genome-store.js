// Packed per-organism genomes: one fixed-width record per organism id, each condition's allele
// stored as code = output + 1 (0 = no rule) in `bits` bits (2 bits when n ≤ 3, 4 when n ≤ 15,
// else 8). For n = 3 and 252 conditions that is 63 bytes per organism instead of 252.

const {RecordStore} = require('./streams.js');

function bitsFor(n) { return n + 1 <= 4 ? 2 : n + 1 <= 16 ? 4 : 8; }
function recordBytes(ncond, bits) { return Math.ceil(ncond * bits / 8); }

// decode table: byte → the codes it holds (per = 8 / bits values)
function makeLUT(bits) {
    const per = 8 / bits, mask = (1 << bits) - 1, lut = new Int8Array(256 * per);
    for (let b = 0; b < 256; b++) for (let k = 0; k < per; k++) lut[b * per + k] = ((b >> (k * bits)) & mask) - 1;
    return lut;
}

class GenomeCodec {
    constructor(ncond, n) {
        this.ncond = ncond; this.n = n; this.bits = bitsFor(n); this.bytes = recordBytes(ncond, this.bits);
        this.per = 8 / this.bits; this.mask = (1 << this.bits) - 1; this.lut = this.bits < 8 ? makeLUT(this.bits) : null;
    }
    // Sets condition c of the record at rec[off..] to output v (-1 = no rule).
    set(rec, off, c, v) {
        const bit = c * this.bits, i = off + (bit >> 3), sh = bit & 7;
        rec[i] = (rec[i] & ~(this.mask << sh)) | ((v + 1) << sh);
    }
    get(rec, off, c) { const bit = c * this.bits; return ((rec[off + (bit >> 3)] >> (bit & 7)) & this.mask) - 1; }
    // Unpacks a record into an Int8Array of outputs (-1 = no rule).
    decode(rec, off, into) {
        const g = into || new Int8Array(this.ncond), nc = this.ncond;
        if (!this.lut) { for (let c = 0; c < nc; c++) g[c] = rec[off + c] - 1; return g; }
        const per = this.per, lut = this.lut;
        for (let c = 0, i = off; c < nc; i++) { const base = rec[i] * per; for (let k = 0; k < per && c < nc; k++, c++) g[c] = lut[base + k]; }
        return g;
    }
    encode(g, rec, off) {
        rec.fill(0, off, off + this.bytes);
        for (let c = 0; c < this.ncond; c++) if (g[c] !== -1) this.set(rec, off, c, g[c]);
    }
}

// Read access to a finished genome store (sequential ranges or random ids through the LRU).
class GenomeStore {
    constructor(file, ncond, n, {cacheBytes} = {}) {
        this.codec = new GenomeCodec(ncond, n);
        this.store = new RecordStore(file, this.codec.bytes, {cacheBytes});
        this.records = this.store.records;
    }
    genome(id, into) { return this.codec.decode(this.store.get(id), 0, into); }
    close() { this.store.close(); }
}

module.exports = {GenomeCodec, GenomeStore, bitsFor, recordBytes};
